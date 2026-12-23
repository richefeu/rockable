#!/usr/bin/env python3
"""
Collapse of a granular column made of non-convex R-shapes (3D crosses, L-shaped blocks) and cubes, in a
quasi-2D channel (NSCD test).

Usage:
    python3 column.py prep     ROCKABLE WORKDIR [--n=2000] [--per_stage=340] [--threads=4] [--tol=1e-3] [--dynamic_nl]
    python3 column.py collapse ROCKABLE WORKDIR [--duration=2.5] [--threads=4] [--tol=1e-3] [--dynamic_nl]

prep: the column is built in a box (length L0, width W) closed by a gate, by successive rains of grains
      (stage_1, stage_2, ...): at each stage, a new set of grains is placed on a loose lattice above the grains
      already deposited, and the system is computed during a given time. The last configuration is copied
      to WORKDIR/column.conf.
collapse: the gate is removed (moved far away) and the collapse is computed in WORKDIR/collapse.

The mass properties of the shapes are computed by Rockable (preCompDone n, Monte Carlo integration).
--dynamic_nl: the neighbour list is also updated as soon as a grain has moved by dVerlet / 4 or rotated by 2 degrees
(its points then move by less than dVerlet / 2), so that no contact is missed. With the brute-force neighbour list,
this is about 5 times more expensive for the collapse (list rebuilt very often), so it is not used by default.
"""
import math
import os
import random
import shutil
import subprocess
import sys

# ---------------------------------------------------------------------------------------------------------
# Geometry (SI units)
W = 0.32       # interior width of the channel
L0 = 0.80      # length of the column (distance between the back wall and the gate)
LC = 4.0       # length of the channel
HW = 2.0       # half height of the walls
RW = 0.01      # Minkowski radius of the walls
SPACING = 0.095  # spacing of the lattice used to place the grains (larger than the circumscribed diameters)
GROUP_WALL, GROUP_GRAIN = 0, 1
DT = 2e-4

HEADER = """Rockable 21-08-2022
Integrator NSCD
t {t}
tmax {tmax}
dt {dt}
interVerlet 2e-3
interConf {interConf}
gravity 0 -9.81 0
DVerlet 0.03
dVerlet 0.01
density 0 2700
density 1 2700
forceLaw Default
muContact 0 1 0.3
muContact 1 1 0.5
NSCD_en 0.0
NSCD_tol {tol}
NSCD_iterMax 2000
NSCD_logEvery 10
iconf {iconf}
"""


def plane(name, ex, ez):
    """Rectangle in the xz plane (half extents ex along x, ez along z)"""
    return f"""<
name {name}
radius {RW}
preCompDone y
nv 4
{ex} 0 {ez}
{ex} 0 -{ez}
-{ex} 0 -{ez}
-{ex} 0 {ez}
ne 4
0 1
1 2
2 3
3 0
nf 1
4 0 1 2 3
obb.extent {ex + RW} {RW} {ez + RW}
obb.e1 1 0 0
obb.e2 0 1 0
obb.e3 0 0 1
obb.center 0 0 0
volume 1
I/m 1 1 1
>
"""


def shapes():
    s = plane("Floor", 0.5 * LC + 0.1, 0.5 * W + 0.1)
    s += plane("WallYZ", HW, 0.5 * W + 0.1)          # back wall and gate (rotated about z)
    s += plane("WallXY", 0.5 * LC + 0.1, HW)         # side walls (rotated about x)

    # cube (side 0.05)
    a, r = 0.018, 0.007
    v = [(x, y, z) for z in (-a, a) for y in (-a, a) for x in (-a, a)]
    idx = {p: k for k, p in enumerate(v)}
    edges = set()
    for p in v:
        for k in range(3):
            q = list(p)
            q[k] = -q[k]
            e = tuple(sorted((idx[p], idx[tuple(q)])))
            edges.add(e)
    faces = [[idx[(-a, -a, -a)], idx[(-a, a, -a)], idx[(a, a, -a)], idx[(a, -a, -a)]],
             [idx[(-a, -a, a)], idx[(a, -a, a)], idx[(a, a, a)], idx[(-a, a, a)]],
             [idx[(-a, -a, -a)], idx[(a, -a, -a)], idx[(a, -a, a)], idx[(-a, -a, a)]],
             [idx[(-a, a, -a)], idx[(-a, a, a)], idx[(a, a, a)], idx[(a, a, -a)]],
             [idx[(-a, -a, -a)], idx[(-a, -a, a)], idx[(-a, a, a)], idx[(-a, a, -a)]],
             [idx[(a, -a, -a)], idx[(a, a, -a)], idx[(a, a, a)], idx[(a, -a, a)]]]
    s += polyhedron("Cube", r, v, sorted(edges), faces)

    # L-shaped block: non-convex polygon (outer side c, arm thickness e) extruded over the depth h.
    # The first vertex of each L face is the outer corner, from which the face is star-shaped (the faces
    # are triangulated as fans from their first vertex for the computation of the mass properties).
    c, e, h, r = 0.055, 0.022, 0.022, 0.005
    poly = [(0, 0), (c, 0), (c, e), (e, e), (e, c), (0, c)]
    n = len(poly)
    v = [(x, y, -0.5 * h) for x, y in poly] + [(x, y, 0.5 * h) for x, y in poly]
    edges = [(k, (k + 1) % n) for k in range(n)] + [(n + k, n + (k + 1) % n) for k in range(n)] + \
            [(k, n + k) for k in range(n)]
    faces = [list(range(n)), [n + k for k in range(n)]] + \
            [[k, (k + 1) % n, n + (k + 1) % n, n + k] for k in range(n)]
    s += polyhedron("Lblock", r, v, edges, faces)

    # 3D cross: three orthogonal sticks (sphero-polyline, no face)
    b, r = 0.028, 0.009
    v = [(0, 0, 0), (b, 0, 0), (-b, 0, 0), (0, b, 0), (0, -b, 0), (0, 0, b), (0, 0, -b)]
    edges = [(0, k) for k in range(1, 7)]
    s += polyhedron("Cross", r, v, edges, [])
    return s


def polyhedron(name, r, v, edges, faces):
    s = f"<\nname {name}\nradius {r}\npreCompDone n\nMCnstep 200000\n"
    s += f"nv {len(v)}\n" + "".join(f"{x} {y} {z}\n" for x, y, z in v)
    s += f"ne {len(edges)}\n" + "".join(f"{i} {j}\n" for i, j in edges)
    s += f"nf {len(faces)}\n" + "".join(f"{len(f)} " + " ".join(map(str, f)) + "\n" for f in faces)
    s += ">\n"
    return s


C45 = math.sqrt(0.5)


def walls(gate=True):
    w = [("Floor", (0.5 * LC, -RW, 0), (1, 0, 0, 0)),
         ("WallYZ", (-RW, HW, 0), (C45, 0, 0, C45)),
         ("WallXY", (0.5 * LC, HW, -0.5 * W - RW), (C45, C45, 0, 0)),
         ("WallXY", (0.5 * LC, HW, 0.5 * W + RW), (C45, C45, 0, 0))]
    # the gate is the last driven body; when removed, it is moved far above the channel
    w.append(("WallYZ", (L0 + RW, HW if gate else 100.0, 0), (C45, 0, 0, C45)))
    return w


def wall_line(name, p, q):
    return (f"{name} {GROUP_WALL} 0 1  {p[0]} {p[1]} {p[2]}  0 0 0  0 0 0  {q[0]} {q[1]} {q[2]} {q[3]}  "
            f"0 0 0  0 0 0\n")


def rand_quat():
    u1, u2, u3 = random.random(), random.random(), random.random()
    return (math.sqrt(1 - u1) * math.sin(2 * math.pi * u2), math.sqrt(1 - u1) * math.cos(2 * math.pi * u2),
            math.sqrt(u1) * math.sin(2 * math.pi * u3), math.sqrt(u1) * math.cos(2 * math.pi * u3))


def new_grains(n, y0, k0):
    """n grains on a lattice above y0 (equal proportions of crosses, L-blocks and cubes, in a random order)"""
    nx = int((L0 - 0.01) / SPACING)
    nz = int((W - 0.01) / SPACING)
    x0 = 0.5 * (L0 - (nx - 1) * SPACING)
    z0 = -0.5 * (nz - 1) * SPACING
    lines, k = [], 0
    names = [("Cross", "Lblock", "Cube")[(k0 + k) % 3] for k in range(n)]
    random.shuffle(names)
    while k < n:
        iy = k // (nx * nz)
        ix = (k // nz) % nx
        iz = k % nz
        p = (x0 + ix * SPACING + random.uniform(-0.005, 0.005), y0 + iy * SPACING,
             z0 + iz * SPACING + random.uniform(-0.005, 0.005))
        vel = tuple(random.uniform(-0.1, 0.1) for _ in range(3))
        q = rand_quat()
        lines.append(f"{names[k]} {GROUP_GRAIN} 0 1  {p[0]:.6f} {p[1]:.6f} {p[2]:.6f}  "
                     f"{vel[0]:.4f} {vel[1]:.4f} {vel[2]:.4f}  0 0 0  "
                     f"{q[0]:.8f} {q[1]:.8f} {q[2]:.8f} {q[3]:.8f}  0 0 0  0 0 0\n")
        k += 1
    return lines


def read_conf(fname):
    """Header values (t, iconf) and the particle lines of the grains"""
    with open(fname) as f:
        lines = f.readlines()
    t, grains, nDriven, k = 0.0, [], 0, 0
    while k < len(lines):
        tok = lines[k].split()
        if tok and tok[0] == "t":
            t = float(tok[1])
        elif tok and tok[0] == "nDriven":
            nDriven = int(tok[1])
        elif tok and tok[0] == "Particles":
            n = int(tok[1])
            k += 1
            parts = []
            while len(parts) < n:
                if lines[k].strip() and not lines[k].startswith("#"):
                    parts.append(lines[k])
                k += 1
            grains = parts[nDriven:]
            continue
        k += 1
    return t, grains


def top_of(grains):
    return max((float(l.split()[5]) for l in grains), default=0.0)


def last_conf(d):
    ids = sorted(int(f[4:]) for f in os.listdir(d) if f.startswith("conf") and f[4:].isdigit())
    return os.path.join(d, f"conf{ids[-1]}")


def run(rk, d, inp, threads):
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "shapes.shp"), "w") as f:
        f.write(shapes())
    with open(os.path.join(d, "input.txt"), "w") as f:
        f.write(inp)
    with open(os.path.join(d, "log"), "w") as log, open(os.path.join(d, "time.txt"), "w") as tf:
        subprocess.run(["/usr/bin/time", "-p", rk, "-j", str(threads), "input.txt"], cwd=d, stdout=log,
                       stderr=tf, check=True)


def build_input(t, tmax, interConf, tol, grains, gate):
    w = walls(gate)
    inp = HEADER.format(t=t, tmax=tmax, dt=DT, interConf=interConf, tol=tol, iconf=0)
    inp += f"nDriven {len(w)}\nshapeFile shapes.shp\nParticles {len(w) + len(grains)}\n"
    inp += "".join(wall_line(*x) for x in w) + "".join(grains)
    return inp


def prep(rk, wd, opts):
    random.seed(1)
    n, per_stage = int(opts.get("n", 2000)), int(opts.get("per_stage", 340))
    threads, tol = int(opts.get("threads", 4)), float(opts.get("tol", 1e-3))
    t, grains, stage = 0.0, [], 0
    while len(grains) < n:
        stage += 1
        m = min(per_stage, n - len(grains))
        y0 = (top_of(grains) + SPACING) if grains else 0.06
        grains = grains + new_grains(m, y0, len(grains))
        duration = 1.5 if len(grains) >= n else 0.9
        d = os.path.join(wd, f"stage_{stage}")
        run(rk, d, build_input(t, t + duration, 0.1, tol, grains, True), threads)
        t, grains = read_conf(last_conf(d))
        print(f"stage {stage}: {len(grains)} grains, t = {t:g} s, top = {top_of(grains):.3f} m, "
              f"{open(os.path.join(d, 'time.txt')).read().split()[3]} s user", flush=True)
    shutil.copy(last_conf(d), os.path.join(wd, "column.conf"))
    shutil.copy(os.path.join(d, "shapes.shp"), os.path.join(wd, "shapes.shp"))


def collapse(rk, wd, opts):
    threads, tol = int(opts.get("threads", 4)), float(opts.get("tol", 1e-3))
    duration = float(opts.get("duration", 2.5))
    t, grains = read_conf(os.path.join(wd, "column.conf"))
    d = os.path.join(wd, "collapse")
    run(rk, d, build_input(t, t + duration, 0.05, tol, grains, False), threads)
    print(f"collapse: {len(grains)} grains, from t = {t:g} s to {t + duration:g} s, "
          f"{open(os.path.join(d, 'time.txt')).read().split()[3]} s user", flush=True)


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = {a[2:].split("=")[0]: a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--") and "=" in a}
    if len(args) < 3 or args[0] not in ("prep", "collapse"):
        print(__doc__)
        sys.exit(1)
    if "--dynamic_nl" in sys.argv:
        global HEADER
        HEADER = HEADER.replace("dVerlet 0.01\n", "dVerlet 0.01\ndynamicUpdateNL 1\ndispUpdateNL 0.0025\nangleUpdateNL 2\n")
    rk, wd = os.path.abspath(args[1]), os.path.abspath(args[2])
    os.makedirs(wd, exist_ok=True)
    (prep if args[0] == "prep" else collapse)(rk, wd, opts)


if __name__ == "__main__":
    main()
