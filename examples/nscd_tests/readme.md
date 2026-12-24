# Validation of the NSCD integrator

Tests of the integrator `NSCD` (Non-Smooth Contact Dynamics), described in the page
[Integration schemes](https://richefeu.github.io/rockable/integrationSchemes.html) of the documentation.

```sh
python3 validate.py /path/to/rockable                          # all the checks (a few seconds)
python3 validate.py /path/to/rockable --only=sphere_plane      # a single case
```

`validate.py` runs small simulations and compares them with analytical solutions: rolling and sliding, impacts,
rolling and twisting resistances, tipping, rocking block, free rotation, Delassus operators, non-convex shapes.
The case `restart` checks that a computation restarted from a conf-file gives the same result as without interruption.
It is also run by `ctest` (tests `NSCD_*`).

| File                     | Content                                                                   |
|--------------------------|---------------------------------------------------------------------------|
| `validate.py`            | The comparisons with the analytical solutions                             |
| `sphere_plane`           | A sphere thrown on a plane, as a plain input file                         |
| `cube_slope`             | A cube on a slope, as a plain input file                                  |
| `deposit/gen_deposit.py` | Writes the input files of a gravitational deposit (NSCD, or smooth DEM)   |
| `compare_deposits.py`    | Compares deposits computed with NSCD and with the smooth DEM              |
| `convergence_study.py`   | Effect of the convergence criterion and of its tolerance                  |
| `benchmark_parallel.py`  | Speed-up of the parallel solver                                           |
| `make_figure_data.py`    | Parameter sweeps of the validation cases, written as CSV files            |
| `render_see.py`          | Images of conf-files made with `see -s` (needs Pillow and a display)      |
