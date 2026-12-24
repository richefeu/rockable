#!/usr/bin/env python3
"""
Validation suite of the NSCD integrator of Rockable (comparison with analytical solutions).

Usage:
    python3 validate.py /path/to/rockable [workdir] [--only=case1,case2,...] [--threads=N]

Cases:
    sphere_plane   sphere thrown on a plane: rolling without sliding, fn = mg, no penetration
    cube_slope     cube on a slope: sticking (mu > tan(theta)) or sliding with a = g (sin - mu cos)
    sphere_incline sphere on a slope, x(t) vs mu, without and with rolling resistance
                   (Nezamabadi & Radjai, Sect. 5.1)
    bouncing       oblique impact of a sphere on a plane, for en, et and mu (Sect. 5.3)
    twisting       twisting friction between two spheres (Sect. 5.2)
    capsule_rolling  capsule (sphero-segment) rolling on a slope (two contacts: no rolling resistance)
    block_tipping  tall sphero-block on a slope: tipping (initial angular acceleration) or rest
    rocking        rocking block (Housner): impact on the opposite edge, maximum tilt after the impact
    free_rotation  free rotation: asymmetric box about its intermediate axis (flip), spinning needle
    delassus       Delassus operators of a random cluster vs finite differences
    cube_vee       cube sliding in a non-convex V-shaped trough (eight contacts with the same body)
    table_slope    non-convex 'table' (four legs) on a slope: normal forces of the downhill and uphill legs
    restart        computation interrupted and restarted from a conf-file: same result as without interruption
"""
import math
import os
import subprocess
import sys
import tempfile

# ---------------------------------------------------------------------------- shapes
PLAN = """<
name Plan
radius 0.05
preCompDone y
nv 4
2 0 0.5
2 0 -0.5
-2 0 -0.5
-2 0 0.5
ne 4
0 1
1 2
2 3
3 0
nf 1
4 0 1 2 3
obb.extent 2.05 0.05 0.55
obb.e1 1 0 0
obb.e2 0 1 0
obb.e3 0 0 1
obb.center 0 0 0
volume 1
I/m 1 1 1
>
"""

# horizontal plate in the xy plane (normal along z)
PLATEZ = PLAN.replace("name Plan", "name PlateZ").replace("2 0 0.5\n2 0 -0.5\n-2 0 -0.5\n-2 0 0.5",
                                                          "1 1 0\n1 -1 0\n-1 -1 0\n-1 1 0").replace(
    "obb.extent 2.05 0.05 0.55", "obb.extent 1.05 1.05 0.05")

SPHERE = """<
name Sphere
radius 0.08
preCompDone y
nv 1
0 0 0
ne 0
nf 0
obb.extent 0.08 0.08 0.08
obb.e1 1 0 0
obb.e2 0 1 0
obb.e3 0 0 1
obb.center 0 0 0
volume 0.002144660584851
I/m 0.00256 0.00256 0.00256
>
"""
SPHERE_RADIUS = 0.08
SPHERE_VOLUME = 0.002144660584851

a = 0.04
CUBE = "<\nname Cube\nradius 0.01\npreCompDone y\nnv 8\n"
CUBE += "".join(f"{x} {y} {z}\n" for x, y, z in [(-a, -a, -a), (a, -a, -a), (a, a, -a), (-a, a, -a),
                                                 (-a, -a, a), (a, -a, a), (a, a, a), (-a, a, a)])
CUBE += "ne 12\n" + "".join(f"{i} {j}\n" for i, j in [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7),
                                                       (7, 4), (0, 4), (1, 5), (2, 6), (3, 7)])
CUBE += "nf 6\n" + "".join("4 " + " ".join(map(str, f)) + "\n"
                           for f in [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (3, 7, 6, 2), (0, 4, 7, 3),
                                     (1, 2, 6, 5)])
CUBE += """obb.extent 0.05 0.05 0.05
obb.e1 1 0 0
obb.e2 0 1 0
obb.e3 0 0 1
obb.center 0 0 0
volume 0.000980
I/m 0.00163 0.00163 0.00163
>
"""


# ---------------------------------------------------------------------------- tools
def header(dt, tmax, interConf, gravity, DVerlet, dVerlet, interVerlet=None, extra=""):
    if interVerlet is None:
        interVerlet = 10 * dt
    return f"""Rockable 21-08-2022
Integrator NSCD
t 0
tmax {tmax}
dt {dt}
interVerlet {interVerlet}
interConf {interConf}
gravity {gravity[0]} {gravity[1]} {gravity[2]}
DVerlet {DVerlet}
dVerlet {dVerlet}
forceLaw Default
{extra}
iconf 0
"""


def particle(name, group, h, pos, vel=(0, 0, 0), Q=(1, 0, 0, 0), vrot=(0, 0, 0)):
    vals = [name, group, 0, h, *pos, *vel, 0, 0, 0, *Q, *vrot, 0, 0, 0]
    return " ".join(str(x) for x in vals) + "\n"


def run_case(rockable, workdir, name, shapes, inp, driving=None):
    d = os.path.join(workdir, name)
    os.makedirs(d, exist_ok=True)
    for f in os.listdir(d):
        if f.startswith("conf"):
            os.remove(os.path.join(d, f))
    with open(os.path.join(d, "shapes.shp"), "w") as f:
        f.write(shapes)
    with open(os.path.join(d, "input.txt"), "w") as f:
        f.write(inp)
    if driving is not None:
        with open(os.path.join(d, "drivingSystem.txt"), "w") as f:
            f.write(driving)
    with open(os.path.join(d, "log"), "w") as log:
        subprocess.run([rockable, "-j", str(NTHREADS), "input.txt"], cwd=d, stdout=log, stderr=subprocess.STDOUT,
                       check=True)
    confs = [int(f[4:]) for f in os.listdir(d) if f.startswith("conf") and f[4:].isdigit()]
    return read_conf(os.path.join(d, f"conf{max(confs)}"))


def read_conf(fname):
    """Returns (particles, interactions) as lists of dicts"""
    parts, inters = [], []
    with open(fname) as f:
        lines = f.readlines()
    k = 0
    while k < len(lines):
        tok = lines[k].split()
        if tok and tok[0] == "Particles":
            n = int(tok[1])
            k += 1
            while len(parts) < n:
                t = lines[k].split()
                k += 1
                if not t or t[0].startswith("#"):
                    continue
                v = list(map(float, t[1:]))
                parts.append({"name": t[0], "pos": v[3:6], "vel": v[6:9], "Q": v[12:16], "vrot": v[16:19]})
            continue
        if tok and tok[0] == "Interactions":
            n = int(tok[1])
            for l in lines[k + 1:k + 1 + n]:
                v = l.split()
                i, j = int(v[0]), int(v[1])
                x = list(map(float, v[5:]))
                inters.append({"i": i, "j": j, "n": x[0:3], "dn": x[3], "pos": x[4:7], "fn": x[10], "ft": x[11:14],
                               "mom": x[14:17]})
            k += n + 1
            continue
        k += 1
    return parts, inters


results = []
NTHREADS = 1  # number of threads given to rockable (option --threads=N)


def check(case, what, sim, theory, tol_rel=1e-3, tol_abs=1e-9):
    ok = abs(sim - theory) <= max(tol_abs, tol_rel * abs(theory))
    results.append((case, what, sim, theory, ok))
    return ok


# ---------------------------------------------------------------------------- cases
def case_sphere_plane(rk, wd):
    R, rho, g, v0 = 0.08, 2700.0, 9.81, 0.2
    m = rho * SPHERE_VOLUME
    inp = header(1e-4, 0.5, 0.5, (0, -g, 0), 0.08, 0.02, extra=f"density 0 {rho}\ndensity 1 {rho}\n"
                 "muContact 0 1 0.3\nNSCD_en 0.1\nNSCD_tol 1e-6")
    inp += "nDriven 1\nshapeFile shapes.shp\nParticles 2\n"
    inp += particle("Plan", 0, 1.0, (0, -0.05, 0))
    inp += particle("Sphere", 1, 1.0, (0.7, 0.3, 0), vel=(-v0, 0, 0))
    parts, inters = run_case(rk, wd, "sphere_plane", PLAN + SPHERE, inp)
    s = parts[1]
    check("sphere_plane", "vx (rolling)", -s["vel"][0], 5.0 / 7.0 * v0)
    check("sphere_plane", "wz R / vx", s["vrot"][2] * R / s["vel"][0], -1.0)
    check("sphere_plane", "fn / mg", inters[0]["fn"] / (m * g), 1.0, tol_rel=1e-6)
    # a residual gap of the order of g dt^2 may remain after the impact (Newton impact law)
    check("sphere_plane", "dn", inters[0]["dn"], 0.0, tol_abs=g * 1e-8)


def case_cube_slope(rk, wd):
    g, tan_t = 9.81, 0.5
    th = math.atan(tan_t)
    grav = (g * math.sin(th), -g * math.cos(th), 0)
    t, dt = 0.5, 1e-3
    for mu in (0.4, 0.6):
        inp = header(dt, t, t, grav, 0.02, 0.01, extra=f"density 0 2700\ndensity 1 2700\n"
                     f"muContact 0 1 {mu}\nmuContact 1 1 {mu}\nNSCD_tol 1e-6")
        inp += "nDriven 1\nshapeFile shapes.shp\nParticles 2\n"
        inp += particle("Plan", 0, 1.0, (0, -0.05, 0))
        inp += particle("Cube", 1, 1.0, (0, 0.05, 0))
        parts, inters = run_case(rk, wd, f"cube_slope_mu{mu}", PLAN + CUBE, inp)
        c = parts[1]
        acc = max(0.0, g * (math.sin(th) - mu * math.cos(th)))
        check(f"cube_slope mu={mu}", "vx", c["vel"][0], acc * t, tol_abs=1e-9)
        check(f"cube_slope mu={mu}", "x (implicit Euler)", c["pos"][0], 0.5 * acc * t * (t + dt), tol_abs=1e-9)
        check(f"cube_slope mu={mu}", "y (no sinking)", c["pos"][1], 0.05, tol_abs=1e-8)
        check(f"cube_slope mu={mu}", "rotation angle", 2 * math.acos(min(1.0, abs(c["Q"][0]))), 0.0, tol_abs=1e-6)


def case_sphere_incline(rk, wd):
    """Sphere (R = 10 mm, rho = 2500) on a plane inclined at 30 deg (g = 10), x(t = 0.1 s) vs mu"""
    R, rho, g = 0.01, 2500.0, 10.0
    th = math.radians(30.0)
    grav = (g * math.sin(th), -g * math.cos(th), 0)
    t, dt = 0.1, 1e-5
    h = R / SPHERE_RADIUS
    for mur in (0.0, 0.1):
        mu_c = 2.0 / 7.0 * math.tan(th) + 5.0 / 7.0 * mur  # rolling with resistance mur * R * fn
        for mu in (0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.5):
            inp = header(dt, t, t, grav, 0.005, 0.002, extra=f"density 0 {rho}\ndensity 1 {rho}\n"
                         f"muContact 0 1 {mu}\nmurContact 0 1 {mur}\nNSCD_tol 1e-8")
            inp += "nDriven 1\nshapeFile shapes.shp\nParticles 2\n"
            inp += particle("Plan", 0, 1.0, (0, -0.05, 0))
            inp += particle("Sphere", 1, h, (0, R, 0))
            parts, inters = run_case(rk, wd, f"sphere_incline_mur{mur}_mu{mu}", PLAN + SPHERE, inp)
            if mu < mu_c:
                acc = g * (math.sin(th) - mu * math.cos(th))  # roll and slip
            else:
                acc = 5.0 / 7.0 * g * (math.sin(th) - mur * math.cos(th))  # roll (with resistance)
            check(f"sphere_incline mur={mur} mu={mu}", "x(0.1 s)", parts[1]["pos"][0],
                  0.5 * acc * t * (t + dt), tol_rel=1e-3, tol_abs=1e-8)


def case_bouncing(rk, wd):
    """Sphere (R = 10 mm) hitting a plane with Vx = -Vy = 1 m/s, no gravity"""
    R, rho = 0.01, 2500.0
    h = R / SPHERE_RADIUS
    dt = 1e-5
    for en in (0.0, 0.5, 1.0):
        for et in (-1.0, 0.0, 1.0):
            mu_c = (1 + et) / (1 + en) * 2.0 / 7.0  # tan(theta-) = 1
            for mu in (0.1, 0.2, 0.4):
                inp = header(dt, 2e-3, 2e-3, (0, 0, 0), 0.005, 0.002, extra=f"density 0 {rho}\ndensity 1 {rho}\n"
                             f"muContact 0 1 {mu}\nNSCD_en {en}\nNSCD_et {et}\nNSCD_tol 1e-8")
                inp += "nDriven 1\nshapeFile shapes.shp\nParticles 2\n"
                inp += particle("Plan", 0, 1.0, (0, -0.05, 0))
                inp += particle("Sphere", 1, h, (0, R + 5e-4, 0), vel=(1.0, -1.0, 0))
                parts, inters = run_case(rk, wd, f"bouncing_en{en}_et{et}_mu{mu}", PLAN + SPHERE, inp)
                s = parts[1]
                eta = min(mu, mu_c)
                vx = 1.0 - eta * (1 + en)
                case = f"bouncing en={en} et={et} mu={mu}"
                check(case, "Vx+", s["vel"][0], vx, tol_abs=1e-6)
                check(case, "Vy+", s["vel"][1], en, tol_abs=1e-6)
                check(case, "wz+", s["vrot"][2], -2.5 * (1.0 - vx) / R, tol_abs=1e-3)


def case_twisting(rk, wd):
    """Sphere I (R = 9 mm) on sphere II (R = 10 mm), torque 0.4 N.mm applied on sphere I about the normal (z).
    Sphere I is driven (x, y fixed, imposed vertical force -m_I g and torque), sphere II is free and lies on a
    frictionless fixed plate (no gravity on free bodies)."""
    rho, g, text = 2500.0, 10.0, 0.4e-3
    RI, RII = 0.009, 0.010
    mI = rho * 4.0 / 3.0 * math.pi * RI ** 3
    mII = rho * 4.0 / 3.0 * math.pi * RII ** 3
    II, III = 0.4 * mI * RI ** 2, 0.4 * mII * RII ** 2
    fn = mI * g
    Rr = RI * RII / (RI + RII)
    mut_c = text / (Rr * fn) * III / (II + III)
    t, dt = 0.1, 1e-4
    # actual masses used by Rockable (shape volume)
    mI_rk = rho * SPHERE_VOLUME * (RI / SPHERE_RADIUS) ** 3
    for mut in (0.2, 0.5, 0.65, 0.75, 1.0):
        inp = header(dt, t, t, (0, 0, 0), 0.005, 0.002, extra=f"density 0 {rho}\ndensity 1 {rho}\ndensity 2 {rho}\n"
                     f"muContact 0 1 0.0\nmuContact 1 2 0.5\nmutContact 1 2 {mut}\nNSCD_tol 1e-8")
        inp += "nDriven 2\nshapeFile shapes.shp\nParticles 3\n"
        inp += particle("PlateZ", 0, 1.0, (0, 0, -RII - 0.05))
        inp += particle("Sphere", 2, RI / SPHERE_RADIUS, (0, 0, RII + RI))
        inp += particle("Sphere", 1, RII / SPHERE_RADIUS, (0, 0, 0))
        driving = f"Control _z_For_ 1 {-mI_rk * g}\nControl _zrot_Mom_ 1 {text}\n"
        parts, inters = run_case(rk, wd, f"twisting_mut{mut}", PLATEZ + SPHERE, inp, driving)
        if mut < mut_c:
            wI = t * (text - mut * Rr * fn) / II
            wII = t * mut * Rr * fn / III
        else:
            wI = wII = t * text / (II + III)
        case = f"twisting mut={mut} (mut_c={mut_c:.3f})"
        check(case, "wz sphere I", parts[1]["vrot"][2], wI, tol_rel=2e-3)
        check(case, "wz sphere II", parts[2]["vrot"][2], wII, tol_rel=2e-3)


# ---------------------------------------------------------------------------- non-spherical shapes
def capsule_shape(r, L, name="Capsule"):
    """Sphero-segment (capsule) of axis z: returns (shape text, volume, inertia/mass (x, y, z))"""
    Vc, Vs = math.pi * r * r * L, 4.0 / 3.0 * math.pi * r ** 3
    V = Vc + Vs
    fc, fs = Vc / V, Vs / V
    Ia = fc * 0.5 * r * r + fs * 0.4 * r * r  # axial (z)
    It = fc * (r * r / 4 + L * L / 12) + fs * (0.4 * r * r + L * L / 4 + 3 * L * r / 8)  # transverse
    txt = f"""<
name {name}
radius {r}
preCompDone y
nv 2
0 0 {-L / 2}
0 0 {L / 2}
ne 1
0 1
nf 0
obb.extent {r} {r} {L / 2 + r}
obb.e1 1 0 0
obb.e2 0 1 0
obb.e3 0 0 1
obb.center 0 0 0
volume {V}
I/m {It} {It} {Ia}
>
"""
    return txt, V, (It, It, Ia)


def box_shape(bx, by, bz, r, name="Block"):
    """Sphero-box of overall dimensions bx, by, bz and Minkowski radius r.
    The inertia given to Rockable is the one of the full box (bx, by, bz): the analytical solutions use the same values."""
    hx, hy, hz = bx / 2 - r, by / 2 - r, bz / 2 - r
    verts = [(-hx, -hy, -hz), (hx, -hy, -hz), (hx, hy, -hz), (-hx, hy, -hz),
             (-hx, -hy, hz), (hx, -hy, hz), (hx, hy, hz), (-hx, hy, hz)]
    V = 8 * hx * hy * hz + 8 * r * (hx * hy + hy * hz + hx * hz) + 2 * math.pi * r * r * (hx + hy + hz) \
        + 4.0 / 3.0 * math.pi * r ** 3
    I = ((by * by + bz * bz) / 12, (bx * bx + bz * bz) / 12, (bx * bx + by * by) / 12)
    txt = f"<\nname {name}\nradius {r}\npreCompDone y\nnv 8\n"
    txt += "".join(f"{x} {y} {z}\n" for x, y, z in verts)
    txt += "ne 12\n" + "".join(f"{i} {j}\n" for i, j in [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7),
                                                          (7, 4), (0, 4), (1, 5), (2, 6), (3, 7)])
    txt += "nf 6\n" + "".join("4 " + " ".join(map(str, f)) + "\n"
                              for f in [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (3, 7, 6, 2), (0, 4, 7, 3),
                                        (1, 2, 6, 5)])
    txt += f"""obb.extent {bx / 2} {by / 2} {bz / 2}
obb.e1 1 0 0
obb.e2 0 1 0
obb.e3 0 0 1
obb.center 0 0 0
volume {V}
I/m {I[0]} {I[1]} {I[2]}
>
"""
    return txt, V, I


def capsule_rolling_solution(g, th, k, mu, mur_eff):
    """Capsule rolling on a slope (2 vertex-face contacts). k = I_axis / (m r^2), mur_eff = mu_r R / r.
    Returns (acceleration, rolls without sliding)"""
    mu_c = k * (math.tan(th) - mur_eff) / (1 + k) + mur_eff
    if mu >= mu_c:
        return g * (math.sin(th) - mur_eff * math.cos(th)) / (1 + k), True
    return g * (math.sin(th) - mu * math.cos(th)), False


def case_capsule_rolling(rk, wd):
    """Capsule (r = 20 mm, segment L = 100 mm, axis z) released on a plane inclined at 30 deg (g = 10).
    It is supported by two vertex-face contacts, so that the rolling resistance is NOT applied (it is only applied
    to pairs of bodies with a single contact). Regimes: rolling without sliding / rolling and sliding."""
    r, L, rho, g = 0.02, 0.1, 2500.0, 10.0
    th = math.radians(30.0)
    grav = (g * math.sin(th), -g * math.cos(th), 0)
    t, dt = 0.2, 1e-4
    shp, V, Im = capsule_shape(r, L)
    k = Im[2] / (r * r)
    for mur in (0.0, 0.1):
        for mu in (0.1, 0.3):
            inp = header(dt, t, t, grav, 0.01, 0.005, extra=f"density 0 {rho}\ndensity 1 {rho}\n"
                         f"muContact 0 1 {mu}\nmurContact 0 1 {mur}\nNSCD_tol 1e-8")
            inp += "nDriven 1\nshapeFile shapes.shp\nParticles 2\n"
            inp += particle("Plan", 0, 1.0, (0, -0.05, 0))
            inp += particle("Capsule", 1, 1.0, (0, r, 0))
            parts, inters = run_case(rk, wd, f"capsule_mur{mur}_mu{mu}", PLAN + shp, inp)
            c = parts[1]
            acc, rolls = capsule_rolling_solution(g, th, k, mu, 0.0)
            case = f"capsule mur={mur} mu={mu} ({'roll' if rolls else 'slip'})"
            check(case, "x(0.2 s)", c["pos"][0], 0.5 * acc * t * (t + dt), tol_rel=1e-4, tol_abs=1e-9)
            if rolls:
                check(case, "wz r / vx", c["vrot"][2] * r / c["vel"][0], -1.0, tol_rel=1e-6)
            check(case, "wx, wy (no wobble)", abs(c["vrot"][0]) + abs(c["vrot"][1]), 0.0, tol_abs=1e-9)
            check(case, "y (no sinking)", c["pos"][1], r, tol_abs=1e-7)
            check(case, "contact torques", max(abs(m) for I in inters for m in I["mom"]), 0.0, tol_abs=0.0)


def case_block_tipping(rk, wd):
    """Tall sphero-block (b = 50 mm along the slope, h = 150 mm, c = 100 mm, r = 2 mm) on a slope, mu = 1.
    If tan(theta) > (b/2 - r)/(h/2) it tips over its lower rounded edge: the initial angular acceleration is
    alpha0 = g (h/2 sin - (b/2 - r) cos) / (I/m + (b/2 - r)^2 + (h/2)^2) (rotation about the contact line,
    four contacts initially, the two upper ones opening). Otherwise, it remains at rest."""
    bx, by, bz, r, rho, g = 0.05, 0.15, 0.1, 0.002, 2500.0, 10.0
    shp, V, Im = box_shape(bx, by, bz, r)
    t, dt = 0.002, 1e-5
    for tan_t in (0.25, 0.5):
        th = math.atan(tan_t)
        grav = (g * math.sin(th), -g * math.cos(th), 0)
        inp = header(dt, t, t, grav, 0.01, 0.005, extra=f"density 0 {rho}\ndensity 1 {rho}\n"
                     f"muContact 0 1 1.0\nNSCD_tol 1e-10\nNSCD_iterMax 5000")
        inp += "nDriven 1\nshapeFile shapes.shp\nParticles 2\n"
        inp += particle("Plan", 0, 1.0, (0, -0.05, 0))
        inp += particle("Block", 1, 1.0, (0, by / 2, 0))
        parts, inters = run_case(rk, wd, f"block_tipping_tan{tan_t}", PLAN + shp, inp)
        blk = parts[1]
        dx, dy = bx / 2 - r, by / 2
        torque = dy * math.sin(th) - dx * math.cos(th)
        case = f"block tan(theta)={tan_t} ({'tips' if torque > 0 else 'rests'})"
        if torque > 0:
            alpha0 = g * torque / (Im[2] + dx * dx + dy * dy)
            check(case, "wz(t) / (alpha0 t)", -blk["vrot"][2] / (alpha0 * t), 1.0, tol_rel=1e-2)
            nopen = sum(1 for I in inters if I["fn"] == 0.0)
            check(case, "upper contacts open", float(len(inters) - nopen), 2.0, tol_abs=0.0)
        else:
            check(case, "wz", blk["vrot"][2], 0.0, tol_abs=1e-9)
            check(case, "x", blk["pos"][0], 0.0, tol_abs=1e-10)


def rocking_reference(b, h, r, Im, theta0, g):
    """Rocking sphero-block (half-width b, half-height h, Minkowski radius r, I/m = Im) released at rest with a
    tilt theta0 on a horizontal plane (pivot = rounded edge, rolling without sliding, then inelastic impact on
    the opposite edge without bouncing nor sliding: conservation of the angular momentum about the new pivot).
    Returns (w_before, w_after, theta1): angular velocities just before and after the impact, and maximum tilt
    after the impact (from the conservation of energy)."""
    d, ey = b - r, h - r
    J0 = Im + h * h + d * d  # (I + m (h^2 + d^2)) / m: inertia about the contact point when the block is flat
    w_minus = math.sqrt(2 * g * (d * math.sin(theta0) + ey * math.cos(theta0) - ey) / J0)
    ratio = (Im + h * h - d * d) / J0
    w_plus = ratio * w_minus
    E = 0.5 * J0 * w_plus ** 2 / g  # height gained by the centre of mass
    lo, hi = 0.0, math.atan2(d, ey)  # solve d sin(t) + ey cos(t) - ey = E (increasing part)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if d * math.sin(mid) + ey * math.cos(mid) - ey < E:
            lo = mid
        else:
            hi = mid
    return w_minus, w_plus, 0.5 * (lo + hi), ratio


def run_rocking(rk, wd, name, dt, interConf, tmax, theta0=0.15):
    bx, by, bz, r, rho, g = 0.1, 0.3, 0.1, 0.002, 2500.0, 9.81
    shp, V, Im = box_shape(bx, by, bz, r)
    d, ey = bx / 2 - r, by / 2 - r
    yc = r + d * math.sin(theta0) + ey * math.cos(theta0)
    Q = (math.cos(theta0 / 2), 0, 0, math.sin(theta0 / 2))
    inp = header(dt, tmax, interConf, (0, -g, 0), 0.02, 0.01, extra=f"density 0 {rho}\ndensity 1 {rho}\n"
                 f"muContact 0 1 1.0\nNSCD_tol 1e-8\nNSCD_iterMax 5000")
    inp += "nDriven 1\nshapeFile shapes.shp\nParticles 2\n"
    inp += particle("Plan", 0, 1.0, (0, -0.05, 0))
    inp += particle("Block", 1, 1.0, (0, yc, 0), Q=Q)
    run_case(rk, wd, name, PLAN + shp, inp)
    return rocking_reference(bx / 2, by / 2, r, Im[2], theta0, g)


def signed_tilt(p):
    """Rotation angle about z of a body (planar rotation)"""
    return 2 * math.atan2(p["Q"][3], p["Q"][0])


def case_rocking(rk, wd):
    """Rocking block (Housner): sphero-block 100 x 300 x 100 mm (r = 2 mm), tilted by 0.15 rad on its left edge
    and released. It rotates back and impacts the plane with its right edge (two vertex-face contacts open, two
    others impact). The ratio of the angular velocities is (I/m + h^2 - d^2) / (I/m + h^2 + d^2), which reduces to
    Housner's 1 - 3/2 sin^2(alpha) for sharp edges. The maximum tilt after the impact is checked."""
    theta0 = 0.15
    w_minus, w_plus, theta1, ratio = run_rocking(rk, wd, "rocking", 1e-5, 1e-3, 0.6, theta0)
    d = os.path.join(wd, "rocking")
    ids = sorted(int(f[4:]) for f in os.listdir(d) if f.startswith("conf") and f[4:].isdigit())
    angles = [signed_tilt(read_conf(os.path.join(d, f"conf{i}"))[0][1]) for i in ids]
    # first crossing of zero, then minimum (rotation in the other direction)
    k0 = next(k for k, a in enumerate(angles) if a <= 0.0)
    theta1_sim = -min(angles[k0:])
    case = f"rocking (theta0 = {theta0}, ratio = {ratio:.4f})"
    check(case, "max tilt after impact", theta1_sim, theta1, tol_rel=1e-3)


# ---------------------------------------------------------------------------- rigid body dynamics
def qmat(Q):
    """Rotation matrix of the unit quaternion Q = (w, x, y, z)"""
    w, x, y, z = Q
    return [[1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
            [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
            [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)]]


def mv(A, u):
    return [sum(A[a][b] * u[b] for b in range(3)) for a in range(3)]


def mtv(A, u):
    return [sum(A[b][a] * u[b] for b in range(3)) for a in range(3)]


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def norm(a):
    return math.sqrt(dot(a, a))


def rodrigues(phi, u):
    """Rotation of the vector u by the rotation vector phi (exact)"""
    th = norm(phi)
    if th == 0.0:
        return list(u)
    k = [x / th for x in phi]
    kxu = cross(k, u)
    ku = dot(k, u)
    return [u[a] * math.cos(th) + kxu[a] * math.sin(th) + k[a] * ku * (1 - math.cos(th)) for a in range(3)]


def free_rotation_errors(rk, wd, name, shp, Im, bname, w0, dt, tmax, gyro, nconf=30):
    """Free rotation of a single body (no contact, no gravity) with the initial angular velocity w0 (body frame =
    world frame at t = 0). Returns the maximum errors over the conf files: angular velocity in the body frame
    compared with a fine RK4 integration of the Euler equations (relative to |w0|), norm and direction of the
    angular momentum in the world frame, kinetic energy, and the minimum of the second body-frame component"""
    inp = header(dt, tmax, tmax / nconf, (0, 0, 0), 0.01, 0.005,
                 extra=f"density 0 2700\nNSCD_tol 1e-6\nNSCD_gyroscopic {gyro}")
    inp += "nDriven 0\nshapeFile shapes.shp\nParticles 1\n" + particle(bname, 0, 1.0, (0, 0, 0), vrot=w0)
    run_case(rk, wd, name, shp, inp)
    d = os.path.join(wd, name)

    def euler(wb):  # body frame, I dw/dt = (I w) x w
        Iw = [Im[a] * wb[a] for a in range(3)]
        return [c / Im[a] for a, c in enumerate(cross(Iw, wb))]

    L0 = [Im[a] * w0[a] for a in range(3)]
    E0 = dot(L0, w0)
    wb, t = list(w0), 0.0
    h = min(1e-5, 0.01 / norm(w0))
    err = {"w": 0.0, "L": 0.0, "dir": 0.0, "E": 0.0, "wymin": 0.0}
    for k in range(1, nconf + 1):
        while t < k * tmax / nconf - 1e-12:  # reference (RK4)
            k1 = euler(wb)
            k2 = euler([wb[a] + 0.5 * h * k1[a] for a in range(3)])
            k3 = euler([wb[a] + 0.5 * h * k2[a] for a in range(3)])
            k4 = euler([wb[a] + h * k3[a] for a in range(3)])
            wb = [wb[a] + h / 6 * (k1[a] + 2 * k2[a] + 2 * k3[a] + k4[a]) for a in range(3)]
            t += h
        p = read_conf(os.path.join(d, f"conf{k}"))[0][0]
        R = qmat(p["Q"])
        wbs = mtv(R, p["vrot"])  # angular velocity in the body frame
        Lb = [Im[a] * wbs[a] for a in range(3)]
        L = mv(R, Lb)  # angular momentum (per unit mass) in the world frame
        err["w"] = max(err["w"], norm([wbs[a] - wb[a] for a in range(3)]) / norm(w0))
        err["L"] = max(err["L"], abs(norm(L) / norm(L0) - 1.0))
        err["dir"] = max(err["dir"], 1.0 - dot(L, L0) / (norm(L) * norm(L0)))
        err["E"] = max(err["E"], abs(dot(Lb, wbs) / E0 - 1.0))
        err["wymin"] = min(err["wymin"], wbs[1])
    return err


def case_free_rotation(rk, wd):
    """Free rotation (no contact, no gravity).
    (1) Box with three different principal moments of inertia, spun about its intermediate axis with a small
    perturbation: the rotation is unstable and the body flips (Dzhanibekov effect). The angular velocity in the body
    frame is compared with a fine RK4 integration of the Euler equations, and the angular momentum in the world frame
    must be conserved. With NSCD_gyroscopic midpoint (default), the energy and |L| are conserved up to the round-off;
    with the explicit gyroscopic term, they drift at first order in dt.
    (2) Elongated capsule (aspect ratio 11) spinning about its axis at 1000 rad/s, with a small transverse angular
    velocity: Omega dt ~ 0.1 for the precession, for which the explicit term is unstable."""
    shp, V, Im = box_shape(0.1, 0.2, 0.3, 0.005)
    w0 = (0.05, 10.0, 0.0)
    # the orientation update (first order) makes the direction of L drift by an angle of the order of w dt
    for gyro, dt, tol_w, tol_L, tol_dir in (("midpoint", 1e-3, 1e-3, 1e-9, 1e-5), ("explicit", 1e-4, 2e-3, 1e-3, 1e-7)):
        e = free_rotation_errors(rk, wd, f"free_rotation_{gyro}", shp, Im, "Block", w0, dt, 3.0, gyro)
        case = f"free rotation flip, {gyro} dt={dt}"
        check(case, "flip: min wy / wy0", e["wymin"] / w0[1], -1.0, tol_rel=5e-3)
        check(case, "|w - w_ref| / |w0|", e["w"], 0.0, tol_abs=tol_w)
        check(case, "| |L| / |L0| - 1 |", e["L"], 0.0, tol_abs=tol_L)
        check(case, "| E / E0 - 1 |", e["E"], 0.0, tol_abs=2 * tol_L)
        check(case, "1 - cos(L, L0)", e["dir"], 0.0, tol_abs=tol_dir)
    shp, V, Im = capsule_shape(0.01, 0.2)
    e = free_rotation_errors(rk, wd, "free_rotation_needle", shp, Im, "Capsule", (1.0, 0.0, 1000.0), 1e-4, 1.0,
                             "midpoint", nconf=10)
    case = "free rotation needle, midpoint dt=1e-4"
    # phase error of the midpoint rule on the precession: (Omega dt)^2 / 12 ~ 8e-4 relative, i.e. ~ 0.8 rad over 1 s
    check(case, "|w - w_ref| / |w0|", e["w"], 0.0, tol_abs=2e-3)
    check(case, "| |L| / |L0| - 1 |", e["L"], 0.0, tol_abs=1e-9)
    check(case, "| E / E0 - 1 |", e["E"], 0.0, tol_abs=1e-9)


def delassus_errors(rk, wd, hs=(1e-8,)):
    """Delassus operators of the first step of a random cluster of anisotropic boxes, capsules and spheres with
    random orientations above a fixed plane (all contact types, 3 and 6 unknowns), written by Rockable
    (NSCD_dumpDelassus), compared with an independent computation by finite differences: a unit local impulse
    (force or torque) is applied, the velocity jumps of the bodies are computed with the inverse inertia
    R diag(1/I) R^T obtained from the quaternions of the conf file, the bodies are moved by +/- h with exact
    rotations, and the relative velocity of the material points located at the contact point is obtained by
    central differences."""
    import random
    rnd = random.Random(1)
    rho = 2500.0
    box, Vb, Ib = box_shape(0.06, 0.1, 0.16, 0.005)
    cap, Vc, Ic = capsule_shape(0.02, 0.08)
    shapes = {"Plan": (1.0, (1, 1, 1)), "Block": (Vb, Ib), "Capsule": (Vc, Ic), "Sphere": (SPHERE_VOLUME,
                                                                                          (0.00256,) * 3)}
    inp = header(1e-4, 1e-4, 1e-4, (0, -9.81, 0), 0.05, 0.03,
                 extra="density 0 2500\ndensity 1 2500\ndensity 2 2500\nmuContact 0 1 0.5\nmuContact 1 1 0.5\n"
                 "muContact 1 2 0.5\nmuContact 0 2 0.5\nmuContact 2 2 0.5\nmurContact 1 2 0.1\nmutContact 2 2 0.1\n"
                 "murContact 0 2 0.1\nNSCD_gapMax 0.03\nNSCD_dumpDelassus 1")
    nb = 18
    inp += f"nDriven 1\nshapeFile shapes.shp\nParticles {nb + 1}\n" + particle("Plan", 0, 1.0, (0, -0.05, 0))
    names = []
    for k in range(nb):
        name = ("Block", "Capsule", "Sphere")[k % 3]
        h = 0.3 if name == "Sphere" else 1.0
        Q = [rnd.gauss(0, 1) for _ in range(4)]
        nQ = norm(Q)
        pos = (rnd.uniform(-0.12, 0.12), rnd.uniform(0.05, 0.3), rnd.uniform(-0.12, 0.12))
        inp += particle(name, 1 if name == "Block" else 2, h, pos, Q=[q / nQ for q in Q])
        names.append((name, h))
    run_case(rk, wd, "delassus", PLAN + box + cap + SPHERE, inp)
    d = os.path.join(wd, "delassus")
    parts = read_conf(os.path.join(d, "conf0"))[0]
    bodies = [None]  # driven plan: infinite mass
    for k, (name, h) in enumerate(names):
        V, Im = shapes[name]
        m = rho * V * h ** 3
        bodies.append((m, [m * h * h * x for x in Im], qmat(parts[k + 1]["Q"]), parts[k + 1]["pos"]))

    def jumps(b, p, mom, rb):  # velocity jumps of body b for the impulse p and impulsive torque mom at rb
        if bodies[b] is None:
            return [0.0] * 3, [0.0] * 3
        m, I, R, _ = bodies[b]
        L = mtv(R, [x + y for x, y in zip(cross(rb, p), mom)])  # body frame
        return [x / m for x in p], mv(R, [L[a] / I[a] for a in range(3)])

    errors, pairs = {}, []
    for hfd in hs:
        errmax, Wmax, nc, n6 = 0.0, 0.0, 0, 0
        with open(os.path.join(d, "NSCD_delassus.txt")) as f:
            for line in f:
                x = line.split()
                i, j, ndof = int(x[0]), int(x[1]), int(x[2])
                vals = list(map(float, x[3:]))
                frame = [vals[0:3], vals[3:6], vals[6:9]]
                ri, rj = vals[9:12], vals[12:15]
                W = vals[15:]
                nc += 1
                n6 += (ndof == 6)
                for b in range(ndof):
                    e = frame[b % 3]
                    p, mom = (e, [0.0] * 3) if b < 3 else ([0.0] * 3, e)
                    dvi, dwi = jumps(i, p, mom, ri)
                    dvj, dwj = jumps(j, [-x for x in p], [-x for x in mom], rj)
                    # relative velocity of the material points at the contact point (central differences)
                    def disp(s):
                        di = [s * hfd * dvi[a] + rodrigues([s * hfd * x for x in dwi], ri)[a] - ri[a] for a in range(3)]
                        dj = [s * hfd * dvj[a] + rodrigues([s * hfd * x for x in dwj], rj)[a] - rj[a] for a in range(3)]
                        return [di[a] - dj[a] for a in range(3)]
                    up, um = disp(1.0), disp(-1.0)
                    U = [(up[a] - um[a]) / (2 * hfd) for a in range(3)]
                    Om = [dwi[a] - dwj[a] for a in range(3)]
                    for a in range(ndof):
                        wfd = dot(U, frame[a]) if a < 3 else dot(Om, frame[a - 3])
                        errmax = max(errmax, abs(W[a * ndof + b] - wfd))
                        Wmax = max(Wmax, abs(wfd))
                        if hfd == hs[0]:
                            pairs.append((W[a * ndof + b], wfd, a == b))
        errors[hfd] = errmax / Wmax
    return nc, n6, errors, pairs


def case_delassus(rk, wd):
    nc, n6, errors, _ = delassus_errors(rk, wd)
    case = f"Delassus ({nc} contacts, {n6} with 6 unknowns)"
    check(case, "max |W - W_fd| / max |W|", errors[1e-8], 0.0, tol_abs=1e-8)


# ---------------------------------------------------------------------------- non-convex shapes
def vee_shape(L, W, r, name="Vee"):
    """Non-convex V-shaped trough (two faces at 45 deg, valley line along x): faces z = y and z = -y, 0 <= y <= W"""
    txt = f"""<
name {name}
radius {r}
preCompDone y
nv 6
{-L} 0 0
{L} 0 0
{L} {W} {W}
{-L} {W} {W}
{L} {W} {-W}
{-L} {W} {-W}
ne 7
0 1
1 2
2 3
3 0
1 4
4 5
5 0
nf 2
4 0 1 2 3
4 0 5 4 1
obb.extent {L + r} {W / 2 + r} {W + r}
obb.e1 1 0 0
obb.e2 0 1 0
obb.e3 0 0 1
obb.center 0 {W / 2} 0
volume 1
I/m 1 1 1
>
"""
    return txt


def table_shape(d, c, yb, yt, r, name="Table"):
    """Non-convex 'table' made of edges only (union of capsules): four legs at x = +/-d, z = +/-c, from y = yb (feet)
    to y = yt, joined at the top, and two feet edges along z. The origin is taken as the centre of mass (the volume
    and the inertia are arbitrary: the body is not expected to rotate)."""
    verts = [(-d, yb, -c), (-d, yb, c), (d, yb, -c), (d, yb, c), (-d, yt, -c), (-d, yt, c), (d, yt, -c), (d, yt, c)]
    edges = [(0, 4), (1, 5), (2, 6), (3, 7), (4, 6), (5, 7), (4, 5), (6, 7), (0, 1), (2, 3)]
    txt = f"<\nname {name}\nradius {r}\npreCompDone y\nnv 8\n" + "".join(f"{x} {y} {z}\n" for x, y, z in verts)
    txt += f"ne {len(edges)}\n" + "".join(f"{i} {j}\n" for i, j in edges)
    txt += f"""nf 0
obb.extent {d + r} {(yt - yb) / 2 + r} {c + r}
obb.e1 1 0 0
obb.e2 0 1 0
obb.e3 0 0 1
obb.center 0 {(yt + yb) / 2} 0
volume 0.001
I/m 0.005 0.005 0.005
>
"""
    return txt


def case_cube_vee(rk, wd):
    """Cube (80 mm, r = 5 mm) lying in a fixed non-convex V-shaped trough (faces at 45 deg) inclined along its valley
    (tan(theta) = 0.5). Each face carries N = m g cos(theta) / sqrt(2) (eight vertex-face contacts between the same
    pair of bodies), so that the cube slides if tan(theta) > sqrt(2) mu, with a = g (sin - sqrt(2) mu cos)."""
    g, tan_t, rho = 9.81, 0.5, 2500.0
    th = math.atan(tan_t)
    grav = (g * math.sin(th), -g * math.cos(th), 0)
    t, dt = 0.3, 1e-3
    b, r = 0.08, 0.005
    shp, V, Im = box_shape(b, b, b, r, name="CubeR")
    m = rho * V
    yc = (b / 2 + 0.005) * math.sqrt(2.0)  # the faces of the cube touch the faces of the trough
    Q = (math.cos(math.pi / 8), math.sin(math.pi / 8), 0, 0)  # 45 deg about x
    for mu in (0.2, 0.4):
        inp = header(dt, t, t, grav, 0.02, 0.01, extra=f"density 0 {rho}\ndensity 1 {rho}\n"
                     f"muContact 0 1 {mu}\nNSCD_tol 1e-8")
        inp += "nDriven 1\nshapeFile shapes.shp\nParticles 2\n"
        inp += particle("Vee", 0, 1.0, (0, 0, 0))
        inp += particle("CubeR", 1, 1.0, (0, yc, 0), Q=Q)
        parts, inters = run_case(rk, wd, f"cube_vee_mu{mu}", vee_shape(1.0, 0.1, 0.005) + shp, inp)
        c = parts[1]
        acc = max(0.0, g * (math.sin(th) - math.sqrt(2.0) * mu * math.cos(th)))
        case = f"cube in V mu={mu} ({'slides' if acc > 0 else 'sticks'})"
        check(case, "vx", c["vel"][0], acc * t, tol_rel=1e-6, tol_abs=1e-9)
        check(case, "x (implicit Euler)", c["pos"][0], 0.5 * acc * t * (t + dt), tol_rel=1e-6, tol_abs=1e-9)
        check(case, "y, z (no sinking)", abs(c["pos"][1] - yc) + abs(c["pos"][2]), 0.0, tol_abs=1e-8)
        if acc > 0.0:
            # friction along the valley on all contacts: the normal forces of the two faces are determined
            N = m * g * math.cos(th) / math.sqrt(2.0)
            for side, sgn in (("face z = y", -1.0), ("face z = -y", 1.0)):
                fn = sum(I["fn"] for I in inters if I["n"][2] * sgn > 0.0)
                check(case, f"sum fn on {side}", fn / N, 1.0, tol_rel=1e-6)
        else:
            # sticking: the distribution between the two faces is undetermined (friction in the plane of the faces);
            # the resultant balances the weight and the forces are inside the Coulomb cones
            F = [sum(I["fn"] * I["n"][a] + I["ft"][a] for I in inters) for a in range(3)]
            check(case, "|F + m g| / (m g)", norm([F[a] + m * grav[a] for a in range(3)]) / (m * g), 0.0, tol_abs=1e-6)
            viol = max(0.0, max(norm(I["ft"]) - mu * I["fn"] for I in inters)) / (m * g)
            check(case, "Coulomb violation", viol, 0.0, tol_abs=1e-9)
        check(case, "nb of loaded contacts", float(sum(1 for I in inters if I["fn"] > 0.0)), 8.0, tol_abs=0.0)


def case_table_slope(rk, wd):
    """Non-convex 'table' (edges only, legs at x = +/-d, feet at the depth hc below the centre of mass) on a slope
    (tan(theta) = 0.5), touching it through four vertex-face contacts. It slides (mu = 0.2) or sticks (mu = 0.6)
    without rotating. The moment balance about the centre of mass gives the normal forces of the downhill (x = +d)
    and uphill (x = -d) legs: N_down - N_up = ((hc + r) / d) T, N_down + N_up = m g cos(theta), T being the friction
    force (mu m g cos(theta) when sliding, m g sin(theta) when sticking), applied on the slope, at the depth hc + r
    below the centre of mass."""
    g, tan_t, rho = 9.81, 0.5, 2500.0
    th = math.atan(tan_t)
    grav = (g * math.sin(th), -g * math.cos(th), 0)
    t, dt = 0.3, 1e-3
    d, c, hc, r = 0.08, 0.04, 0.1, 0.01
    shp = table_shape(d, c, -hc, 0.05, r)
    m = rho * 0.001
    for mu in (0.2, 0.6):
        inp = header(dt, t, t, grav, 0.02, 0.01, extra=f"density 0 {rho}\ndensity 1 {rho}\n"
                     f"muContact 0 1 {mu}\nNSCD_tol 1e-8")
        inp += "nDriven 1\nshapeFile shapes.shp\nParticles 2\n"
        inp += particle("Plan", 0, 1.0, (0, -0.05, 0))
        inp += particle("Table", 1, 1.0, (0, hc + r, 0))
        parts, inters = run_case(rk, wd, f"table_mu{mu}", PLAN + shp, inp)
        b = parts[1]
        acc = max(0.0, g * (math.sin(th) - mu * math.cos(th)))
        N = m * g * math.cos(th)
        T = mu * N if acc > 0.0 else m * g * math.sin(th)
        case = f"table mu={mu} ({'slides' if acc > 0 else 'sticks'})"
        check(case, "x (implicit Euler)", b["pos"][0], 0.5 * acc * t * (t + dt), tol_rel=1e-6, tol_abs=1e-9)
        check(case, "rotation angle", 2 * math.acos(min(1.0, abs(b["Q"][0]))), 0.0, tol_abs=1e-6)
        Ndown = sum(I["fn"] for I in inters if I["pos"][0] > b["pos"][0])
        Nup = sum(I["fn"] for I in inters if I["pos"][0] < b["pos"][0])
        arm = hc + r
        check(case, "N_down / N", Ndown / N, 0.5 * (1 + arm / d * T / N), tol_rel=1e-6)
        check(case, "N_up / N", Nup / N, 0.5 * (1 - arm / d * T / N), tol_rel=1e-6)


def case_restart(rk, wd):
    """Cube at rest in the inclined V-shaped trough of case_cube_vee. The packing is hyperstatic, so that the forces
    depend on those of the previous step. A computation restarted from a conf-file must keep the forces of this file,
    and give the same result as the computation without interruption."""
    g, tan_t, rho, mu = 9.81, 0.5, 2500.0, 0.4
    th = math.atan(tan_t)
    grav = (g * math.sin(th), -g * math.cos(th), 0)  # must be written with all its digits in the conf-files
    t, dt = 0.1, 1e-3
    b, r = 0.08, 0.005
    shp, V, Im = box_shape(b, b, b, r, name="CubeR")
    shp = vee_shape(1.0, 0.1, 0.005) + shp
    inp = header(dt, 2 * t, t, grav, 0.02, 0.01, extra=f"density 0 {rho}\ndensity 1 {rho}\n"
                 f"muContact 0 1 {mu}\nNSCD_tol 1e-4\nNSCD_iterMin 1")
    inp += "nDriven 1\nshapeFile shapes.shp\nParticles 2\n"
    inp += particle("Vee", 0, 1.0, (0, 0, 0))
    inp += particle("CubeR", 1, 1.0, (0, (b / 2 + 0.005) * math.sqrt(2.0), 0),
                    Q=(math.cos(math.pi / 8), math.sin(math.pi / 8), 0, 0))
    parts, inters = run_case(rk, wd, "restart_full", shp, inp)
    with open(os.path.join(wd, "restart_full", "conf1")) as f:
        half = f.read()
    parts2, inters2 = run_case(rk, wd, "restart_half", shp, half)

    weight = rho * V * g
    key = lambda I: tuple(I["pos"])
    inters, inters2 = sorted(inters, key=key), sorted(inters2, key=key)
    check("restart", "nb of interactions", float(len(inters2)), float(len(inters)), tol_abs=0.0)
    diff = max(max(abs(I["fn"] - J["fn"]), norm([x - y for x, y in zip(I["ft"], J["ft"])]))
               for I, J in zip(inters, inters2))
    check("restart", "force change / (m g)", diff / weight, 0.0, tol_abs=1e-9)
    check("restart", "position change", norm([x - y for x, y in zip(parts[1]["pos"], parts2[1]["pos"])]), 0.0,
          tol_abs=1e-12)


CASES = {"sphere_plane": case_sphere_plane, "cube_slope": case_cube_slope, "sphere_incline": case_sphere_incline,
         "bouncing": case_bouncing, "twisting": case_twisting, "capsule_rolling": case_capsule_rolling,
         "block_tipping": case_block_tipping, "rocking": case_rocking,
         "free_rotation": case_free_rotation, "delassus": case_delassus,
         "cube_vee": case_cube_vee, "table_slope": case_table_slope,
         "restart": case_restart}


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if not args:
        print(__doc__)
        sys.exit(1)
    rockable = os.path.abspath(args[0])
    workdir = os.path.abspath(args[1]) if len(args) > 1 else tempfile.mkdtemp(prefix="nscd_validation_")
    only = None
    global NTHREADS
    for a in sys.argv[1:]:
        if a.startswith("--threads="):
            NTHREADS = int(a.split("=")[1])
        if a.startswith("--only"):
            only = a.split("=", 1)[1].split(",")
    for name, fn in CASES.items():
        if only is None or name in only:
            fn(rockable, workdir)

    w = max(len(r[0]) for r in results)
    nfail = 0
    for case, what, sim, th, ok in results:
        nfail += 0 if ok else 1
        print(f"{'PASS' if ok else 'FAIL'}  {case:<{w}}  {what:<20} sim = {sim:<14.7g} theory = {th:<14.7g}")
    print(f"\n{len(results) - nfail}/{len(results)} checks passed (work directory: {workdir})")
    sys.exit(1 if nfail else 0)


if __name__ == "__main__":
    main()
