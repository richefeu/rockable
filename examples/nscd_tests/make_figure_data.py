#!/usr/bin/env python3
"""
Generates the data (CSV files) of the figures of the NSCD article.

Usage:
    python3 make_figure_data.py /path/to/rockable OUTPUT_DIR [workdir] [--deposit=dir1,dir2]

The simulations are those of validate.py (same geometries and parameters), with finer parameter sweeps.
The optional --deposit option gives the run directories of gravitational deposits (gen_deposit.py),
whose kineticEnergy.txt and NSCD.txt files are converted.
"""
import math
import os
import sys
import tempfile

import validate as V


def write_csv(fname, header, rows):
    with open(fname, "w") as f:
        f.write(",".join(header) + "\n")
        for r in rows:
            f.write(",".join(f"{x:.10g}" for x in r) + "\n")


def all_confs(d):
    ids = sorted(int(f[4:]) for f in os.listdir(d) if f.startswith("conf") and f[4:].isdigit())
    return [V.read_conf(os.path.join(d, f"conf{i}")) for i in ids]


def fig_cube_slope(rk, wd, out):
    """Velocity and penetration vs time of the cube sliding on the slope, for both local solvers"""
    g, tan_t, mu, dt, t = 9.81, 0.5, 0.4, 1e-3, 0.5
    th = math.atan(tan_t)
    grav = (g * math.sin(th), -g * math.cos(th), 0)
    acc = g * (math.sin(th) - mu * math.cos(th))
    series = {}
    for solver in (0, 1):
        inp = V.header(dt, t, 0.01, grav, 0.02, 0.01, extra=f"density 0 2700\ndensity 1 2700\n"
                       f"muContact 0 1 {mu}\nmuContact 1 1 {mu}\nNSCD_tol 1e-6\nNSCD_localSolver {solver}")
        inp += "nDriven 1\nshapeFile shapes.shp\nParticles 2\n"
        inp += V.particle("Plan", 0, 1.0, (0, -0.05, 0))
        inp += V.particle("Cube", 1, 1.0, (0, 0.05, 0))
        V.run_case(rk, wd, f"fig_cube_solver{solver}", V.PLAN + V.CUBE, inp)
        rows = []
        for k, (parts, inters) in enumerate(all_confs(os.path.join(wd, f"fig_cube_solver{solver}"))):
            c = parts[1]
            dmin = min([I["dn"] for I in inters], default=0.0)
            angle = 2 * math.degrees(math.acos(min(1.0, abs(c["Q"][0]))))
            rows.append((k * 0.01, c["vel"][0], -min(0.0, dmin) * 1000, angle))
        series[solver] = rows
    rows = [(r0[0], acc * r0[0], r0[1], r1[1], r0[2], r1[2], r0[3], r1[3])
            for r0, r1 in zip(series[0], series[1])]
    write_csv(os.path.join(out, "cube_slope.csv"),
              ["t", "v_theory", "v_proposed", "v_radial", "pen_proposed_mm", "pen_radial_mm", "angle_proposed_deg",
               "angle_radial_deg"], rows)


def fig_sphere_incline(rk, wd, out):
    """x(t = 0.1 s) vs mu for a sphere on a 30 deg slope, mu_r = 0 and 0.1"""
    R, rho, g, t, dt = 0.01, 2500.0, 10.0, 0.1, 1e-5
    th = math.radians(30.0)
    grav = (g * math.sin(th), -g * math.cos(th), 0)
    rows = []
    for mu in [0.02 * k for k in range(1, 31)]:
        row = [mu]
        for mur in (0.0, 0.1):
            inp = V.header(dt, t, t, grav, 0.005, 0.002, extra=f"density 0 {rho}\ndensity 1 {rho}\n"
                           f"muContact 0 1 {mu}\nmurContact 0 1 {mur}\nNSCD_tol 1e-8")
            inp += "nDriven 1\nshapeFile shapes.shp\nParticles 2\n"
            inp += V.particle("Plan", 0, 1.0, (0, -0.05, 0))
            inp += V.particle("Sphere", 1, R / V.SPHERE_RADIUS, (0, R, 0))
            parts, _ = V.run_case(rk, wd, "fig_sphere_incline", V.PLAN + V.SPHERE, inp)
            mu_c = 2.0 / 7.0 * math.tan(th) + 5.0 / 7.0 * mur
            acc = g * (math.sin(th) - mu * math.cos(th)) if mu < mu_c else \
                5.0 / 7.0 * g * (math.sin(th) - mur * math.cos(th))
            row += [parts[1]["pos"][0] * 1000, 0.5 * acc * t * t * 1000]
        rows.append(row)
    write_csv(os.path.join(out, "sphere_incline.csv"),
              ["mu", "x_mur0_mm", "x_mur0_theory_mm", "x_mur01_mm", "x_mur01_theory_mm"], rows)


def fig_bouncing(rk, wd, out):
    """Rebound angle vs mu for en in {0, 0.5, 1} and et in {-1, 0, 1}"""
    R, rho, dt = 0.01, 2500.0, 1e-5
    h = R / V.SPHERE_RADIUS
    for et in (-1.0, 0.0, 1.0):
        rows = []
        for mu in [0.025 * k for k in range(0, 25)]:
            row = [mu]
            for en in (0.0, 0.5, 1.0):
                inp = V.header(dt, 2e-3, 2e-3, (0, 0, 0), 0.005, 0.002,
                               extra=f"density 0 {rho}\ndensity 1 {rho}\n"
                               f"muContact 0 1 {mu}\nNSCD_en {en}\nNSCD_et {et}\nNSCD_tol 1e-8")
                inp += "nDriven 1\nshapeFile shapes.shp\nParticles 2\n"
                inp += V.particle("Plan", 0, 1.0, (0, -0.05, 0))
                inp += V.particle("Sphere", 1, h, (0, R + 5e-4, 0), vel=(1.0, -1.0, 0))
                parts, _ = V.run_case(rk, wd, "fig_bouncing", V.PLAN + V.SPHERE, inp)
                vx, vy = parts[1]["vel"][0], parts[1]["vel"][1]
                mu_c = (1 + et) / (1 + en) * 2.0 / 7.0
                vx_th = 1.0 - min(mu, mu_c) * (1 + en)
                row += [math.degrees(math.atan2(vy, vx)), math.degrees(math.atan2(en, vx_th))]
            rows.append(row)
        write_csv(os.path.join(out, f"bouncing_et{int(et)}.csv"),
                  ["mu", "en0", "en0_theory", "en05", "en05_theory", "en1", "en1_theory"], rows)


def fig_twisting(rk, wd, out):
    """Angular velocities of the two spheres vs mu_t"""
    rho, g, text, t, dt = 2500.0, 10.0, 0.4e-3, 0.1, 1e-4
    RI, RII = 0.009, 0.010
    mI = rho * 4.0 / 3.0 * math.pi * RI ** 3
    mII = rho * 4.0 / 3.0 * math.pi * RII ** 3
    II, III = 0.4 * mI * RI ** 2, 0.4 * mII * RII ** 2
    fn, Rr = mI * g, RI * RII / (RI + RII)
    mut_c = text / (Rr * fn) * III / (II + III)
    mI_rk = rho * V.SPHERE_VOLUME * (RI / V.SPHERE_RADIUS) ** 3
    rows = []
    for mut in [0.05 * k for k in range(0, 21)]:
        inp = V.header(dt, t, t, (0, 0, 0), 0.005, 0.002,
                       extra=f"density 0 {rho}\ndensity 1 {rho}\ndensity 2 {rho}\n"
                       f"muContact 0 1 0.0\nmuContact 1 2 0.5\nmutContact 1 2 {mut}\nNSCD_tol 1e-8")
        inp += "nDriven 2\nshapeFile shapes.shp\nParticles 3\n"
        inp += V.particle("PlateZ", 0, 1.0, (0, 0, -RII - 0.05))
        inp += V.particle("Sphere", 2, RI / V.SPHERE_RADIUS, (0, 0, RII + RI))
        inp += V.particle("Sphere", 1, RII / V.SPHERE_RADIUS, (0, 0, 0))
        driving = f"Control _z_For_ 1 {-mI_rk * g}\nControl _zrot_Mom_ 1 {text}\n"
        parts, _ = V.run_case(rk, wd, "fig_twisting", V.PLATEZ + V.SPHERE, inp, driving)
        if mut < mut_c:
            wI, wII = t * (text - mut * Rr * fn) / II, t * mut * Rr * fn / III
        else:
            wI = wII = t * text / (II + III)
        rows.append((mut, parts[1]["vrot"][2], wI, parts[2]["vrot"][2], wII))
    write_csv(os.path.join(out, "twisting.csv"), ["mut", "wI", "wI_theory", "wII", "wII_theory"], rows)


def fig_capsule(rk, wd, out):
    """x(t = 0.2 s) vs mu for the capsule rolling on a 30 deg slope (mu_r = 0 and 0.1, curvature radius)"""
    r, L, rho, g, t, dt = 0.02, 0.1, 2500.0, 10.0, 0.2, 1e-4
    th = math.radians(30.0)
    grav = (g * math.sin(th), -g * math.cos(th), 0)
    shp, Vol, Im = V.capsule_shape(r, L)
    k = Im[2] / (r * r)
    rows = []
    for mu in [0.02 * i for i in range(1, 26)]:
        row = [mu]
        for mur in (0.0, 0.1):
            inp = V.header(dt, t, t, grav, 0.01, 0.005, extra=f"density 0 {rho}\ndensity 1 {rho}\n"
                           f"muContact 0 1 {mu}\nmurContact 0 1 {mur}\nNSCD_tol 1e-8")
            inp += "nDriven 1\nshapeFile shapes.shp\nParticles 2\n"
            inp += V.particle("Plan", 0, 1.0, (0, -0.05, 0))
            inp += V.particle("Capsule", 1, 1.0, (0, r, 0))
            parts, _ = V.run_case(rk, wd, "fig_capsule", V.PLAN + shp, inp)
            acc, _ = V.capsule_rolling_solution(g, th, k, mu, 0.0)  # two contacts: no rolling resistance
            row += [parts[1]["pos"][0] * 1000, 0.5 * acc * t * t * 1000]
        rows.append(row)
    write_csv(os.path.join(out, "capsule.csv"),
              ["mu", "x_mur0_mm", "x_mur0_theory_mm", "x_mur01_mm", "x_mur01_theory_mm"], rows)


def tipping_reference(g, th_s, dx, ey, r, Im, mu, tmax, h=1e-6):
    """Exact tipping of a sphero-block rolling without sliding on its rounded lower edge (radius r) on a slope.
    The core edge (vertex) is at (dx, -ey) from the centre of mass. Coordinates in the slope frame (x downhill).
    Lagrange equation for the tilt angle theta; returns [(t, theta, N, F)] until lift-off (N <= 0),
    sliding (|F| > mu N) or theta = 90 deg."""
    gx, gy = g * math.sin(th_s), -g * math.cos(th_s)

    def geom(q):
        Gy = r + dx * math.sin(q) + ey * math.cos(q)
        Gyp = dx * math.cos(q) - ey * math.sin(q)
        Gypp = -dx * math.sin(q) - ey * math.cos(q)
        A = Gy * Gy + Gyp * Gyp
        Ap = 2 * Gy * Gyp + 2 * Gyp * Gypp
        return Gy, Gyp, Gypp, A, Ap

    def acc(q, w):
        Gy, Gyp, Gypp, A, Ap = geom(q)
        # Gx' = Gy (rolling), V'/m = -(gx Gx' + gy Gy')
        return ((gx * Gy + gy * Gyp) - 0.5 * Ap * w * w) / (A + Im)

    q, w, t, res = 0.0, 0.0, 0.0, []
    while t <= tmax and q < math.pi / 2:
        Gy, Gyp, Gypp, A, Ap = geom(q)
        a = acc(q, w)
        # per unit mass: N = Gy'' - gy, F = Gx'' - gx, with Gx' = Gy and Gy' = Gyp
        N = a * Gyp + w * w * Gypp - gy
        F = a * Gy + w * w * Gyp - gx
        res.append((t, q, N, F))
        if N <= 0.0 or abs(F) > mu * N:
            break
        k1q, k1w = w, acc(q, w)
        k2q, k2w = w + 0.5 * h * k1w, acc(q + 0.5 * h * k1q, w + 0.5 * h * k1w)
        k3q, k3w = w + 0.5 * h * k2w, acc(q + 0.5 * h * k2q, w + 0.5 * h * k2w)
        k4q, k4w = w + h * k3w, acc(q + h * k3q, w + h * k3w)
        q += h / 6 * (k1q + 2 * k2q + 2 * k3q + k4q)
        w += h / 6 * (k1w + 2 * k2w + 2 * k3w + k4w)
        t += h
    return res


def fig_block_tipping(rk, wd, out):
    """Tilt angle vs time of the tall block on the slope (tan(theta) = 0.5, mu = 1)"""
    bx, by, bz, r, rho, g = 0.05, 0.15, 0.1, 0.002, 2500.0, 10.0
    shp, Vol, Im = V.box_shape(bx, by, bz, r)
    th = math.atan(0.5)
    grav = (g * math.sin(th), -g * math.cos(th), 0)
    t, dt = 0.4, 1e-4
    inp = V.header(dt, t, 0.005, grav, 0.01, 0.005, extra=f"density 0 {rho}\ndensity 1 {rho}\n"
                   f"muContact 0 1 1.0\nNSCD_tol 1e-8\nNSCD_iterMax 5000")
    inp += "nDriven 1\nshapeFile shapes.shp\nParticles 2\n"
    inp += V.particle("Plan", 0, 1.0, (0, -0.05, 0))
    inp += V.particle("Block", 1, 1.0, (0, by / 2, 0))
    V.run_case(rk, wd, "fig_block", V.PLAN + shp, inp)
    dx, dy = bx / 2 - r, by / 2
    alpha0 = g * (dy * math.sin(th) - dx * math.cos(th)) / (Im[2] + dx * dx + dy * dy)
    rows = []
    for k, (parts, inters) in enumerate(all_confs(os.path.join(wd, "fig_block"))):
        b = parts[1]
        tk = k * 0.005
        angle = 2 * math.degrees(math.acos(min(1.0, abs(b["Q"][0]))))
        rows.append((tk, angle, math.degrees(0.5 * alpha0 * tk * tk), -b["vrot"][2], alpha0 * tk, len(inters)))
    write_csv(os.path.join(out, "block_tipping.csv"),
              ["t", "angle_deg", "angle_small_t_deg", "w", "w_small_t", "ncontacts"], rows)
    ref = tipping_reference(g, th, dx, by / 2 - r, r, Im[2], 1.0, t)
    step = max(1, len(ref) // 400)
    write_csv(os.path.join(out, "block_tipping_reference.csv"), ["t", "angle_deg", "N_over_m", "F_over_m"],
              [(tt, math.degrees(q), N, F) for (tt, q, N, F) in ref[::step] + [ref[-1]]])
    print(f"  tipping reference stops at t = {ref[-1][0]:.4f} s, angle = {math.degrees(ref[-1][1]):.2f} deg, "
          f"N = {ref[-1][2]:.4g}, F/N = {ref[-1][3] / ref[-1][2] if ref[-1][2] else float('nan'):.4g}")


def rocking_series(b, h, r, Im, theta0, g, tmax, ratio, h_step=1e-6):
    """Reference rocking motion on a horizontal plane: rolling of the rounded edge without sliding, and
    inelastic impacts on the opposite edge (angular velocity multiplied by ratio). Returns [(t, signed tilt)]"""
    d, ey = b - r, h - r

    def acc(q, w):
        Gy = r + d * math.sin(q) + ey * math.cos(q)
        Gyp = d * math.cos(q) - ey * math.sin(q)
        Gypp = -d * math.sin(q) - ey * math.cos(q)
        A = Gy * Gy + Gyp * Gyp
        Ap = 2 * Gy * Gyp + 2 * Gyp * Gypp
        return (-g * Gyp - 0.5 * Ap * w * w) / (A + Im)

    q, w, t, side, res = theta0, 0.0, 0.0, 1.0, []
    k = 0
    while t <= tmax:
        if k % 200 == 0:
            res.append((t, side * q))
        k1q, k1w = w, acc(q, w)
        k2q, k2w = w + 0.5 * h_step * k1w, acc(q + 0.5 * h_step * k1q, w + 0.5 * h_step * k1w)
        k3q, k3w = w + 0.5 * h_step * k2w, acc(q + 0.5 * h_step * k2q, w + 0.5 * h_step * k2w)
        k4q, k4w = w + h_step * k3w, acc(q + h_step * k3q, w + h_step * k3w)
        q += h_step / 6 * (k1q + 2 * k2q + 2 * k3q + k4q)
        w += h_step / 6 * (k1w + 2 * k2w + 2 * k3w + k4w)
        t += h_step
        k += 1
        if q <= 0.0:  # impact on the opposite edge
            q, w, side = -q, -ratio * w, -side
    return res


def fig_rocking(rk, wd, out):
    """Signed tilt vs time of the rocking block (Housner)"""
    theta0, tmax = 0.15, 1.2
    V.run_rocking(rk, wd, "fig_rocking", 1e-5, 2e-3, tmax, theta0)
    bx, by, r = 0.1, 0.3, 0.002
    _, _, Im = V.box_shape(bx, by, 0.1, r)
    _, _, _, ratio = V.rocking_reference(bx / 2, by / 2, r, Im[2], theta0, 9.81)
    rows = [(k * 2e-3, math.degrees(V.signed_tilt(parts[1])))
            for k, (parts, _) in enumerate(all_confs(os.path.join(wd, "fig_rocking")))]
    write_csv(os.path.join(out, "rocking.csv"), ["t", "tilt_deg"], rows)
    ref = rocking_series(bx / 2, by / 2, r, Im[2], theta0, 9.81, tmax, ratio)
    write_csv(os.path.join(out, "rocking_reference.csv"), ["t", "tilt_deg"], [(t, math.degrees(q)) for t, q in ref])


def fig_free_rotation(rk, wd, out):
    """Free rotation of the box about its intermediate axis (validate.py free_rotation): body-frame angular
    velocity (midpoint rule, dt = 1e-3) and RK4 reference; energy error vs time for both gyroscopic schemes"""
    shp, _, Im = V.box_shape(0.1, 0.2, 0.3, 0.005)
    w0, tmax, dtc = (0.05, 10.0, 0.0), 3.0, 0.01
    E0 = sum(Im[a] * w0[a] ** 2 for a in range(3))
    energy = {}
    for gyro, dt in (("midpoint", 1e-3), ("explicit", 1e-4), ("explicit", 1e-3)):
        name = f"fig_free_rotation_{gyro}_{dt}"
        inp = V.header(dt, tmax, dtc, (0, 0, 0), 0.01, 0.005,
                       extra=f"density 0 2700\nNSCD_tol 1e-6\nNSCD_gyroscopic {gyro}")
        inp += "nDriven 0\nshapeFile shapes.shp\nParticles 1\n" + V.particle("Block", 0, 1.0, (0, 0, 0), vrot=w0)
        V.run_case(rk, wd, name, shp, inp)
        rows = []
        for k, (parts, _) in enumerate(all_confs(os.path.join(wd, name))):
            p = parts[0]
            wb = V.mtv(V.qmat(p["Q"]), p["vrot"])
            E = sum(Im[a] * wb[a] ** 2 for a in range(3))
            rows.append((k * dtc, *wb, max(abs(E / E0 - 1.0), 1e-16)))
        energy[(gyro, dt)] = rows
    write_csv(os.path.join(out, "free_rotation.csv"), ["t", "W1", "W2", "W3", "dE"], energy[("midpoint", 1e-3)])
    write_csv(os.path.join(out, "free_rotation_explicit_dt1e-4.csv"), ["t", "W1", "W2", "W3", "dE"],
              energy[("explicit", 1e-4)])
    write_csv(os.path.join(out, "free_rotation_explicit_dt1e-3.csv"), ["t", "W1", "W2", "W3", "dE"],
              energy[("explicit", 1e-3)])

    def euler(wb):
        Iw = [Im[a] * wb[a] for a in range(3)]
        return [c / Im[a] for a, c in enumerate(V.cross(Iw, wb))]

    wb, h, rows = list(w0), 1e-5, [(0.0, *w0)]
    for k in range(1, int(round(tmax / 0.005)) + 1):
        for _ in range(500):  # 0.005 s
            k1 = euler(wb)
            k2 = euler([wb[a] + 0.5 * h * k1[a] for a in range(3)])
            k3 = euler([wb[a] + 0.5 * h * k2[a] for a in range(3)])
            k4 = euler([wb[a] + h * k3[a] for a in range(3)])
            wb = [wb[a] + h / 6 * (k1[a] + 2 * k2[a] + 2 * k3[a] + k4[a]) for a in range(3)]
        rows.append((k * 0.005, *wb))
    write_csv(os.path.join(out, "free_rotation_reference.csv"), ["t", "W1", "W2", "W3"], rows)


def fig_deposit(dirs, labels, out):
    for d, lab in zip(dirs, labels):
        rows = []
        with open(os.path.join(d, "kineticEnergy.txt")) as f:
            for l in f:
                v = l.split()
                if len(v) >= 3:
                    rows.append((float(v[0]), float(v[1]), float(v[2])))
        write_csv(os.path.join(out, f"deposit_{lab}_energy.csv"), ["t", "Etrans", "Erot"], rows)
        rows = []
        with open(os.path.join(d, "NSCD.txt")) as f:
            for l in f:
                v = l.split()
                if len(v) >= 4:
                    rows.append((float(v[0]), float(v[1]), float(v[2]), float(v[3])))
        write_csv(os.path.join(out, f"deposit_{lab}_nscd.csv"), ["t", "ncontacts", "iterations", "crit"], rows)


FIGS = {"cube_slope": fig_cube_slope, "sphere_incline": fig_sphere_incline, "bouncing": fig_bouncing,
        "twisting": fig_twisting, "capsule": fig_capsule, "block_tipping": fig_block_tipping,
        "rocking": fig_rocking, "free_rotation": fig_free_rotation}


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(args) < 2:
        print(__doc__)
        sys.exit(1)
    rk, out = os.path.abspath(args[0]), os.path.abspath(args[1])
    wd = os.path.abspath(args[2]) if len(args) > 2 else tempfile.mkdtemp(prefix="nscd_figures_")
    os.makedirs(out, exist_ok=True)
    only = None
    for a in sys.argv[1:]:
        if a.startswith("--only="):
            only = a.split("=", 1)[1].split(",")
        if a.startswith("--deposit="):
            dirs = a.split("=", 1)[1].split(",")
            fig_deposit(dirs, [os.path.basename(d.rstrip("/")).replace(".", "") for d in dirs], out)
    for name, fn in FIGS.items():
        if only is None or name in only:
            print("generating", name, flush=True)
            fn(rk, wd, out)


if __name__ == "__main__":
    main()
