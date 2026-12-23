"""Generates a gravitational deposit of cubes and spheres in a box (NSCD test).

Usage: python3 gen_deposit.py [--n=6] [--ny=9] [--tmax=2.0] [--dt=...] [--seed=1] [--dem [--kn=1e6]] [--static_nl]
       (writes input.txt and shapes.shp in the current folder;
        n x n x ny particles, the box is sized accordingly;
        --dem: same deposit computed with the smooth DEM of Rockable, for comparison;
        --static_nl: neighbour list updated every interVerlet only (by default, it is also updated as soon as a
        particle has moved by dVerlet / 4 or rotated by 2.5 degrees, i.e. its points have moved by less than dVerlet / 2
        for the largest particles, so that no contact is missed during the impacts))
"""
import argparse, math, random

HEADER = """Rockable 21-08-2022
Integrator NSCD
t 0
tmax 2.0
dt 2e-4
interVerlet 5e-3
interConf 0.1
gravity 0 -9.81 0
DVerlet 0.03
dVerlet 0.015
dynamicUpdateNL 1
dispUpdateNL 0.00375
angleUpdateNL 2.5
density 0 2700
density 1 2700
forceLaw Default
muContact 0 1 0.3
muContact 1 1 0.4
NSCD_en 0.0
NSCD_tol 1e-4
NSCD_iterMax 2000
NSCD_logEvery 10
iconf 0
"""

parser = argparse.ArgumentParser()
parser.add_argument("--n", type=int, default=6, help="number of particles along x and z")
parser.add_argument("--ny", type=int, default=9, help="number of layers")
parser.add_argument("--tmax", type=float, default=2.0)
parser.add_argument("--dem", action="store_true", help="smooth DEM (velocity Verlet, linear spring-dashpot)")
parser.add_argument("--kn", type=float, default=1e6, help="normal (and tangential) stiffness for --dem")
parser.add_argument("--dt", type=float, default=None, help="time step (default: 2e-4 for NSCD, scaled with kn for DEM)")
parser.add_argument("--static_nl", action="store_true", help="neighbour list updated every interVerlet only")
parser.add_argument("--seed", type=int, default=1, help="seed of the random initial state")
opts = parser.parse_args()
if opts.static_nl:
    HEADER = "\n".join(l for l in HEADER.split("\n") if not l.startswith(("dynamicUpdateNL", "dispUpdateNL", "angleUpdateNL")))
HEADER = HEADER.replace("tmax 2.0", f"tmax {opts.tmax}")
if opts.dem:
    # kn = 1e6 N/m: contact duration ~ 2.6e-3 s for the lightest particles (spheres, 1.4 kg), dt = duration / 50
    dt_dem = opts.dt if opts.dt else 5e-5 * math.sqrt(1e6 / opts.kn)
    HEADER = HEADER.replace("Integrator NSCD", "Integrator velocityVerlet").replace("dt 2e-4", f"dt {dt_dem:g}")
    HEADER = "\n".join(l for l in HEADER.split("\n") if not l.startswith("NSCD_"))
    HEADER = HEADER.replace("muContact 1 1 0.4\n", """muContact 1 1 0.4
knContact 0 1 {kn:g}
knContact 1 1 {kn:g}
ktContact 0 1 {kn:g}
ktContact 1 1 {kn:g}
en2Contact 0 1 0.01
en2Contact 1 1 0.01
""".format(kn=opts.kn))
elif opts.dt:
    HEADER = HEADER.replace("dt 2e-4", f"dt {opts.dt:g}")

random.seed(opts.seed)
nx, nz, ny = opts.n, opts.n, opts.ny
spacing = 0.15
half = 0.5 * nx * spacing + 0.05  # interior half width of the box
rw = 0.02           # Minkowski radius of the walls
L = half + 0.1      # half size of the floor and half width of the side walls
Hw = max(1.0, 0.5 * (0.1 + ny * spacing) + 0.35)  # half height of the side walls

shapes = f"""<
name Floor
radius {rw}
preCompDone y
nv 4
{L} 0 {L}
{L} 0 -{L}
-{L} 0 -{L}
-{L} 0 {L}
ne 4
0 1
1 2
2 3
3 0
nf 1
4 0 1 2 3
obb.extent {L + rw} {rw} {L + rw}
obb.e1 1 0 0
obb.e2 0 1 0
obb.e3 0 0 1
obb.center 0 0 0
volume 1
I/m 1 1 1
>
"""
for name, ex, ez in (("WallX", Hw, L), ("WallZ", L, Hw)):
    shapes += f"""<
name {name}
radius {rw}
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
obb.extent {ex + rw} {rw} {ez + rw}
obb.e1 1 0 0
obb.e2 0 1 0
obb.e3 0 0 1
obb.center 0 0 0
volume 1
I/m 1 1 1
>
"""
a = 0.04
verts = [(-a,-a,-a),(a,-a,-a),(a,a,-a),(-a,a,-a),(-a,-a,a),(a,-a,a),(a,a,a),(-a,a,a)]
edges = [(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)]
faces = [(0,3,2,1),(4,5,6,7),(0,1,5,4),(3,7,6,2),(0,4,7,3),(1,2,6,5)]
shapes += "<\nname Cube\nradius 0.01\npreCompDone y\n"
shapes += f"nv 8\n" + "".join(f"{x} {y} {z}\n" for x,y,z in verts)
shapes += f"ne 12\n" + "".join(f"{i} {j}\n" for i,j in edges)
shapes += f"nf 6\n" + "".join("4 " + " ".join(map(str,f)) + "\n" for f in faces)
shapes += """obb.extent 0.05 0.05 0.05
obb.e1 1 0 0
obb.e2 0 1 0
obb.e3 0 0 1
obb.center 0 0 0
volume 0.000980
I/m 0.00163 0.00163 0.00163
>
<
name Sphere
radius 0.05
preCompDone y
nv 1
0 0 0
ne 0
nf 0
obb.extent 0.05 0.05 0.05
obb.e1 1 0 0
obb.e2 0 1 0
obb.e3 0 0 1
obb.center 0 0 0
volume 0.000523599
I/m 0.001 0.001 0.001
>
"""
open("shapes.shp", "w").write(shapes)

def rand_quat():
    u1, u2, u3 = random.random(), random.random(), random.random()
    return (math.sqrt(1-u1)*math.sin(2*math.pi*u2), math.sqrt(1-u1)*math.cos(2*math.pi*u2),
            math.sqrt(u1)*math.sin(2*math.pi*u3), math.sqrt(u1)*math.cos(2*math.pi*u3))

c45 = math.sqrt(0.5)
walls = [
    ("Floor", (0, -rw, 0), (1, 0, 0, 0)),
    ("WallX", (-half - rw, Hw, 0), (c45, 0, 0, c45)),
    ("WallX", (half + rw, Hw, 0), (c45, 0, 0, c45)),
    ("WallZ", (0, Hw, -half - rw), (c45, c45, 0, 0)),
    ("WallZ", (0, Hw, half + rw), (c45, c45, 0, 0)),
]
parts = []
x0 = -0.5 * (nx - 1) * spacing
for iy in range(ny):
    for ix in range(nx):
        for iz in range(nz):
            name = "Cube" if (ix + iy + iz) % 2 == 0 else "Sphere"
            pos = (x0 + ix*spacing + random.uniform(-0.01, 0.01), 0.1 + iy*spacing, x0 + iz*spacing + random.uniform(-0.01, 0.01))
            vel = tuple(random.uniform(-0.2, 0.2) for _ in range(3))
            parts.append((name, pos, vel, rand_quat()))

inp = HEADER
inp += f"nDriven {len(walls)}\nshapeFile shapes.shp\nParticles {len(walls) + len(parts)}\n"
for name, p, q in walls:
    inp += f"{name} 0 0 1  {p[0]} {p[1]} {p[2]}  0 0 0  0 0 0  {q[0]} {q[1]} {q[2]} {q[3]}  0 0 0  0 0 0\n"
for name, p, v, q in parts:
    inp += f"{name} 1 0 1  {p[0]:.6f} {p[1]:.6f} {p[2]:.6f}  {v[0]:.4f} {v[1]:.4f} {v[2]:.4f}  0 0 0  {q[0]:.8f} {q[1]:.8f} {q[2]:.8f} {q[3]:.8f}  0 0 0  0 0 0\n"
open("input.txt", "w").write(inp)
