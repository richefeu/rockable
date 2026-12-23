#!/usr/bin/env python3
"""
Convergence study of the NLGS iterations (criteria, tolerance, warm start, N_iac), in the spirit of
Sect. 6.3 of Nezamabadi & Radjai.

Usage:
    python3 convergence_study.py /path/to/rockable START_CONF OUTPUT_CSV [workdir] [--jobs=4] [--steps=100]
    python3 convergence_study.py OUTPUT_CSV --split      (only writes the per-series CSV files)

START_CONF is a configuration file of a (quasi-static) deposit made with gen_deposit.py (the file shapes.shp
must be in the same directory). Each configuration of the solver is run during a given number of time steps
from this state, and the following quantities are recorded:
  - the mean number of NLGS iterations per time step,
  - the global balance error |sum of the vertical forces on the walls - weight| / weight,
  - the ratio K between the mean lateral force on the side walls and the vertical force on the floor,
  - the translational kinetic energy at the end of the run.
"""
import concurrent.futures
import math
import os
import shutil
import subprocess
import sys
import tempfile

import validate as V


def read_volumes(shapes_file):
    vols, name = {}, None
    with open(shapes_file) as f:
        for l in f:
            t = l.split()
            if not t:
                continue
            if t[0] == "name":
                name = t[1]
            elif t[0] == "volume" and name is not None:
                vols[name] = float(t[1])
    return vols


def read_header(conf):
    """densities per group, gravity, nDriven, t, dt"""
    dens, g, nDriven, t, dt = {}, None, 0, 0.0, 0.0
    with open(conf) as f:
        for l in f:
            v = l.split()
            if not v:
                continue
            if v[0] == "density":
                dens[int(v[1])] = float(v[2])
            elif v[0] == "gravity":
                g = tuple(map(float, v[1:4]))
            elif v[0] == "nDriven":
                nDriven = int(v[1])
            elif v[0] == "t":
                t = float(v[1])
            elif v[0] == "dt":
                dt = float(v[1])
            elif v[0] == "Particles":
                break
    return dens, g, nDriven, t, dt


def particle_groups(conf):
    """(name, group, homothety) of the particles"""
    res = []
    with open(conf) as f:
        lines = f.readlines()
    k = next(i for i, l in enumerate(lines) if l.startswith("Particles"))
    n = int(lines[k].split()[1])
    for l in lines[k + 1:]:
        t = l.split()
        if not t or t[0].startswith("#"):
            continue
        res.append((t[0], int(t[1]), float(t[3])))
        if len(res) == n:
            break
    return res


def wall_metrics(conf, weight, nDriven):
    """Balance error and lateral/vertical force ratio (walls: 0 floor, 1-2 x-walls, 3-4 z-walls)"""
    parts, inters = V.read_conf(conf)
    F = [[0.0, 0.0, 0.0] for _ in range(nDriven)]
    for I in inters:
        f = [I["fn"] * I["n"][a] + I["ft"][a] for a in range(3)]
        if I["i"] < nDriven:
            for a in range(3):
                F[I["i"]][a] += f[a]
        if I["j"] < nDriven:
            for a in range(3):
                F[I["j"]][a] -= f[a]
    # the walls are pushed downwards by the particles: the sum of their vertical forces is -weight at equilibrium
    Fy = sum(F[k][1] for k in range(nDriven))
    lateral = (abs(F[1][0]) + abs(F[2][0]) + abs(F[3][2]) + abs(F[4][2])) / 4.0
    return abs(Fy + weight) / weight, lateral / abs(F[0][1])


def run_config(args):
    rk, start, wd, name, opts, steps = args
    d = os.path.join(wd, name)
    if os.path.isdir(d):
        shutil.rmtree(d)
    os.makedirs(d)
    src_dir = os.path.dirname(os.path.abspath(start))
    shutil.copy(os.path.join(src_dir, "shapes.shp"), d)
    dens, g, nDriven, t0, dt = read_header(start)
    with open(start) as f:
        txt = f.read()
    txt += f"tmax {t0 + (steps - 0.5) * dt}\ninterConf {10 * dt}\nNSCD_logEvery 1\nNSCD_iterMin 1\nNSCD_iterMax 20000\n"
    txt += "".join(f"{k} {v}\n" for k, v in opts.items())
    with open(os.path.join(d, "start.conf"), "w") as f:
        f.write(txt)
    with open(os.path.join(d, "log"), "w") as log:
        subprocess.run([rk, "start.conf"], cwd=d, stdout=log, stderr=subprocess.STDOUT, check=True)

    vols = read_volumes(os.path.join(d, "shapes.shp"))
    weight = sum(dens[gr] * vols[nm] * h ** 3 for k, (nm, gr, h) in enumerate(particle_groups(start)) if k >= nDriven)
    weight *= math.sqrt(sum(x * x for x in g))
    iters = [float(l.split()[2]) for l in open(os.path.join(d, "NSCD.txt")) if l.strip()]
    confs = sorted(int(f[4:]) for f in os.listdir(d) if f.startswith("conf") and f[4:].isdigit())
    confs = confs[1:]  # the first one is the initial state
    errs, Ks = [], []
    for c in confs:
        e, K = wall_metrics(os.path.join(d, f"conf{c}"), weight, nDriven)
        errs.append(e)
        Ks.append(K)
    # translational kinetic energy at the end of the run
    parts, _ = V.read_conf(os.path.join(d, f"conf{confs[-1]}"))
    pg = particle_groups(start)
    Ek = sum(0.5 * dens[gr] * vols[nm] * h ** 3 * sum(x * x for x in parts[k]["vel"])
             for k, (nm, gr, h) in enumerate(pg) if k >= nDriven)
    meanK = sum(Ks) / len(Ks)
    stdK = math.sqrt(max(0.0, sum(k * k for k in Ks) / len(Ks) - meanK ** 2))
    return name, sum(iters) / len(iters), sum(errs) / len(errs), meanK, stdK, Ek


def split_series(csv_file):
    """Writes one CSV file per series (criterion / warm start / N_iac), next to csv_file, for pgfplots"""
    with open(csv_file) as f:
        header = f.readline().strip().split(",")
        rows = [dict(zip(header, l.strip().split(","))) for l in f if l.strip()]
    base = os.path.splitext(csv_file)[0]
    series = {}
    for r in rows:
        if r["name"] == "reference":
            key = "reference"
        elif r["niac"] != "1":
            key = f"niac_tol{float(r['tol']):g}"
        else:
            key = f"{r['criterion']}_{'fp' if r['warmstart'] == '1' else 'f0'}"
        series.setdefault(key, []).append(r)
    # N_iac series including N_iac = 1 (from the C1 series with warm start)
    for tol in sorted({r["tol"] for r in rows if r["niac"] != "1"}):
        rs = [r for r in rows if r["criterion"] == "C1" and r["warmstart"] == "1" and r["tol"] == tol]
        series[f"niac_all_tol{float(tol):g}"] = sorted(rs, key=lambda r: int(r["niac"]))
    for key, rs in series.items():
        with open(f"{base}_{key}.csv", "w") as f:
            f.write(",".join(header) + "\n")
            for r in rs:
                f.write(",".join(r[h] for h in header) + "\n")


def main():
    if "--split" in sys.argv:
        split_series(os.path.abspath([a for a in sys.argv[1:] if not a.startswith("--")][0]))
        return
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(args) < 3:
        print(__doc__)
        sys.exit(1)
    rk, start, out = os.path.abspath(args[0]), os.path.abspath(args[1]), os.path.abspath(args[2])
    wd = os.path.abspath(args[3]) if len(args) > 3 else tempfile.mkdtemp(prefix="nscd_convergence_")
    jobs, steps = 4, 100
    for a in sys.argv[1:]:
        if a.startswith("--jobs="):
            jobs = int(a.split("=")[1])
        if a.startswith("--steps="):
            steps = int(a.split("=")[1])

    configs = []
    tols = (1e-1, 1e-2, 1e-3, 1e-4, 1e-5)
    for crit in ("quadratic", "C1", "C2", "C3"):
        for tol in tols:
            configs.append((f"{crit}_tol{tol:g}_fp_niac1", {"NSCD_criterion": crit, "NSCD_tol": tol,
                                                             "NSCD_warmStart": 1, "NSCD_nIterAfterConv": 1}))
    for tol in tols:
        configs.append((f"C1_tol{tol:g}_f0_niac1", {"NSCD_criterion": "C1", "NSCD_tol": tol, "NSCD_warmStart": 0,
                                                    "NSCD_nIterAfterConv": 1}))
    for tol in (1e-3, 1e-4):
        for niac in (2, 5, 10, 20, 50):
            configs.append((f"C1_tol{tol:g}_fp_niac{niac}", {"NSCD_criterion": "C1", "NSCD_tol": tol,
                                                             "NSCD_warmStart": 1, "NSCD_nIterAfterConv": niac}))
    configs.append(("reference", {"NSCD_criterion": "quadratic", "NSCD_tol": 1e-7, "NSCD_warmStart": 1,
                                  "NSCD_nIterAfterConv": 1}))

    tasks = [(rk, start, wd, name, opts, steps) for name, opts in configs]
    results = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=jobs) as ex:
        for name, it, err, K, stdK, Ek in ex.map(run_config, tasks):
            results[name] = (it, err, K, stdK, Ek)
            print(f"{name:28s} iter = {it:9.1f}  balance error = {err:.3e}  K = {K:.5f} +- {stdK:.5f}  Ek = {Ek:.3e}",
                  flush=True)

    with open(out, "w") as f:
        f.write("name,criterion,tol,warmstart,niac,iterations,balance_error,K,K_std,Ek\n")
        for name, opts in configs:
            it, err, K, stdK, Ek = results[name]
            f.write(f"{name},{opts['NSCD_criterion']},{opts['NSCD_tol']},{opts['NSCD_warmStart']},"
                    f"{opts['NSCD_nIterAfterConv']},{it},{err},{K},{stdK},{Ek}\n")
    split_series(out)


if __name__ == "__main__":
    main()
