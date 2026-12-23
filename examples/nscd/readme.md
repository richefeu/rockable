# Non-Smooth Contact Dynamics

`column_collapse/column.py` computes the collapse of a column of 2000 rigid grains (3D crosses, L-shaped blocks and
cubes) in a channel, with the integrator `NSCD`
([Integration schemes](https://richefeu.github.io/rockable/integrationSchemes.html)).

```sh
cd column_collapse
python3 column.py prep     /path/to/rockable /path/to/workdir --threads=4   # successive rains of grains
python3 column.py collapse /path/to/rockable /path/to/workdir --threads=4   # about 10 min
```

For a shorter try, add `--n=300 --per_stage=150` to the first command. The results are in the sub-folders
`stage_*` and `collapse` of the working directory. The validation tests are in [`nscd_tests`](../nscd_tests).
