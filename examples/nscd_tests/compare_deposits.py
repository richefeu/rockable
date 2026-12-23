#!/usr/bin/env python3
"""
Comparison of gravitational deposits computed with NSCD and with the smooth DEM (gen_deposit.py).

Usage:
    python3 compare_deposits.py OUTPUT_PREFIX label1=dir1 label2=dir2 ...

For each run directory (containing the conf files, shapes.shp and time.txt written by /usr/bin/time -p),
the last configuration is analysed:
  - packing fraction in a central control volume (particles whose centre is inside, approximation),
  - coordination number Z (pairs of particles in contact per particle, rattlers included) and number of
    contact points per particle,
  - maximum and mean interpenetration (loaded contacts), mean normal force between particles,
  - kinetic energy, CPU time.
Writes OUTPUT_PREFIX_summary.csv and OUTPUT_PREFIX_<label>_forces.csv (probability density of fn / <fn>).
"""
import math
import os
import sys

import validate as V
from convergence_study import read_header, read_volumes, particle_groups


def last_conf(d):
    ids = sorted(int(f[4:]) for f in os.listdir(d) if f.startswith("conf") and f[4:].isdigit())
    return os.path.join(d, f"conf{ids[-1]}")


def analyse(d):
    conf = last_conf(d)
    dens, g, nDriven, t, dt = read_header(conf)
    vols = read_volumes(os.path.join(d, "shapes.shp"))
    pg = particle_groups(conf)
    parts, inters = V.read_conf(conf)
    free = range(nDriven, len(parts))
    vol = [vols[pg[k][0]] * pg[k][2] ** 3 for k in range(len(parts))]
    mass = [dens[pg[k][1]] * vol[k] for k in range(len(parts))]

    # box: interior half width from the position of the x-walls (bodies 1 and 2), floor at y = 0
    half = 0.5 * (parts[2]["pos"][0] - parts[1]["pos"][0]) - 0.02
    ys = sorted(parts[k]["pos"][1] for k in free)
    top = ys[int(0.95 * len(ys))]
    margin = 0.1  # about one particle size
    x0, x1, y0, y1 = -half + margin, half - margin, margin, top - 2 * margin
    vin = sum(vol[k] for k in free if x0 < parts[k]["pos"][0] < x1 and x0 < parts[k]["pos"][2] < x1
              and y0 < parts[k]["pos"][1] < y1)
    phi = vin / ((x1 - x0) ** 2 * (y1 - y0))

    pairs, npoints, fns, dnmin, pens = set(), 0, [], 0.0, []
    for I in inters:
        dnmin = min(dnmin, I["dn"])
        if I["fn"] > 0.0:
            pens.append(max(0.0, -I["dn"]))
        if I["i"] >= nDriven and I["j"] >= nDriven and I["fn"] > 0.0:
            pairs.add((min(I["i"], I["j"]), max(I["i"], I["j"])))
            npoints += 1
            fns.append(I["fn"])
    nfree = len(free)
    Z = 2.0 * len(pairs) / nfree
    zc = 2.0 * npoints / nfree
    fmean = sum(fns) / len(fns)
    Ek = sum(0.5 * mass[k] * sum(x * x for x in parts[k]["vel"]) for k in free)
    cpu = float("nan")
    tf = os.path.join(d, "time.txt")
    if os.path.exists(tf):
        for l in open(tf):
            v = l.replace(",", ".").split()
            if v and v[0] == "user":
                cpu = float(v[1])
    # probability density of fn / <fn>
    nb, xmax = 25, 5.0
    hist = [0] * nb
    for f in fns:
        b = int(f / fmean / xmax * nb)
        if b < nb:
            hist[b] += 1
    pdf = [(xmax * (b + 0.5) / nb, hist[b] / (len(fns) * xmax / nb)) for b in range(nb)]
    return dict(t=t, dt=dt, phi=phi, Z=Z, zc=zc, dnmin=dnmin, penmean=sum(pens) / max(1, len(pens)), fmean=fmean, Ek=Ek, cpu=cpu, height=top, pdf=pdf)


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(1)
    prefix = sys.argv[1]
    res = {}
    for a in sys.argv[2:]:
        lab, d = a.split("=", 1)
        res[lab] = analyse(d)
        r = res[lab]
        print(f"{lab:14s} dt = {r['dt']:.3g}  phi = {r['phi']:.4f}  Z = {r['Z']:.3f}  contacts/particle = {r['zc']:.3f}  "
              f"max penetration = {-r['dnmin'] * 1000:.3f} mm  mean penetration = {r['penmean'] * 1000:.4f} mm  <fn> = {r['fmean']:.2f} N  Ek = {r['Ek']:.2e} J  "
              f"CPU = {r['cpu']:.1f} s")
    with open(prefix + "_summary.csv", "w") as f:
        f.write("label,dt,phi,Z,contacts_per_particle,max_penetration_mm,mean_penetration_mm,fn_mean,Ek,cpu\n")
        for lab, r in res.items():
            f.write(f"{lab},{r['dt']},{r['phi']},{r['Z']},{r['zc']},{-r['dnmin'] * 1000},{r['penmean'] * 1000},{r['fmean']},{r['Ek']},"
                    f"{r['cpu']}\n")
    for lab, r in res.items():
        with open(f"{prefix}_{lab}_forces.csv", "w") as f:
            f.write("f,pdf\n")
            for x, p in r["pdf"]:
                f.write(f"{x},{p}\n")


if __name__ == "__main__":
    main()
