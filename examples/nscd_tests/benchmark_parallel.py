#!/usr/bin/env python3
"""
Performance of the NLGS solver: sequential sweep vs coloured parallel sweep (OpenMP), for several numbers
of threads.

Usage:
    python3 benchmark_parallel.py /path/to/rockable START_CONF OUTPUT_CSV [workdir] [--steps=200]
                                  [--threads=1,2,4,8] [--tol=1e-4] [--modes=2]   (1: colouring, 2: domains)

START_CONF is a configuration file (with shapes.shp in the same directory). Each run restarts from it for a
given number of time steps (the number of threads is given to rockable with -j); the wall-clock time, the mean number of iterations and the mean number of colours
are recorded.
"""
import os
import shutil
import subprocess
import sys
import tempfile
import time

from convergence_study import read_header


def run(rk, start, wd, name, steps, threads, parallel, tol):
    d = os.path.join(wd, name)
    if os.path.isdir(d):
        shutil.rmtree(d)
    os.makedirs(d)
    shutil.copy(os.path.join(os.path.dirname(os.path.abspath(start)), "shapes.shp"), d)
    _, _, _, t0, dt = read_header(start)
    with open(start) as f:
        txt = f.read()
    txt += (f"tmax {t0 + (steps - 0.5) * dt}\ninterConf {steps * dt}\nNSCD_logEvery 1\nNSCD_iterMin 1\n"
            f"NSCD_iterMax 20000\nNSCD_tol {tol}\nNSCD_criterion quadratic\nNSCD_parallel {parallel}\n")
    with open(os.path.join(d, "start.conf"), "w") as f:
        f.write(txt)
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    tic = time.perf_counter()
    with open(os.path.join(d, "log"), "w") as log:
        subprocess.run([rk, "-j", str(threads), "start.conf"], cwd=d, stdout=log, stderr=subprocess.STDOUT,
                       check=True, env=env)
    elapsed = time.perf_counter() - tic
    rows = [l.split() for l in open(os.path.join(d, "NSCD.txt")) if l.strip()]
    iters = sum(float(r[2]) for r in rows) / len(rows)
    ncontacts = sum(float(r[1]) for r in rows) / len(rows)
    ncolors = sum(float(r[4]) for r in rows) / len(rows) if len(rows[0]) > 4 else 1.0
    ninterface = sum(float(r[5]) for r in rows) / len(rows) if len(rows[0]) > 5 else 0.0
    return elapsed / steps, iters, ncontacts, ncolors, ninterface


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(args) < 3:
        print(__doc__)
        sys.exit(1)
    rk, start, out = os.path.abspath(args[0]), os.path.abspath(args[1]), os.path.abspath(args[2])
    wd = os.path.abspath(args[3]) if len(args) > 3 else tempfile.mkdtemp(prefix="nscd_bench_")
    steps, threads, tol = 200, [1, 2, 4, 8], 1e-4
    modes = [(2, "domains")]
    for a in sys.argv[1:]:
        if a.startswith("--steps="):
            steps = int(a.split("=")[1])
        if a.startswith("--threads="):
            threads = [int(x) for x in a.split("=")[1].split(",")]
        if a.startswith("--tol="):
            tol = float(a.split("=")[1])
        if a.startswith("--modes="):
            names = {1: "coloured", 2: "domains"}
            modes = [(int(m), names[int(m)]) for m in a.split("=")[1].split(",")]

    rows = []
    t_step, it, nc, ncol, nint = run(rk, start, wd, "sequential", steps, 1, 0, tol)
    t_seq = t_step
    print(f"sequential            : {t_step * 1e3:8.2f} ms/step  {it:7.1f} it/step  {t_step / it * 1e6:8.2f} us/it  "
          f"{nc:.0f} contacts", flush=True)
    rows.append(("sequential", 1, t_step, it, nc, ncol, nint))
    for mode, label in modes:
        for th in threads:
            t_step, it, nc, ncol, nint = run(rk, start, wd, f"{label}_{th}", steps, th, mode, tol)
            print(f"{label:9s} {th:2d} threads : {t_step * 1e3:8.2f} ms/step  {it:7.1f} it/step  "
                  f"{t_step / it * 1e6:8.2f} us/it  speed-up {t_seq / t_step:5.2f}  ({ncol:.1f} colours/domains, "
                  f"{nint:.0f} interface contacts)", flush=True)
            rows.append((label, th, t_step, it, nc, ncol, nint))

    with open(out, "w") as f:
        f.write("mode,threads,time_per_step,iterations,contacts,colours,interface\n")
        for r in rows:
            f.write(",".join(str(x) for x in r) + "\n")


if __name__ == "__main__":
    main()
