# Examples

Each directory has a `cqlinput` and a `run.sh`, which links the other input files, runs the code and makes all plots. Have a look at the input first, with `python3 ../../python/cql3d_pre.py`. Build the MPI version first (see the main [README](../README.md)).

```bash
cd examples/raytracing && ./run.sh       # -> raytracing.nc, raytracing.pdf
cd examples/iter && ./run.sh             # -> iter.nc, iter.pdf
```

| | `raytracing` | `iter` |
|---|---|---|
| Case | DIII-D, 116 MHz fast waves, 18 rays from GENRAY, and neutral beams; H and D. Regression test 5 | ITER, RF diffusion coefficients from a full-wave code; He3 and T |
| Grid (pitch angle x momentum x surfaces) | 100 x 100 x 32 | 300 x 600 x 60 |
| Steps | 4 of 1 s | 1 of 5 ms |
| Other files | in the repository | `sample_data/iter_sn2/`, 1.4 GB for each species, not in git |

The run writes its messages to `log`. A complete one ends with `>>> END OF CQL3D PROGRAM <<<`.

## Change the run

Edit `cqlinput` and start `run.sh` again. The settings for time steps and plots are in one block at the top of `&setup`, with comments. All inputs are described in `docs/cqlinput_help`.

- More steps: `nstop`, and also `nplot`, `nplt3d` and `nsave`, which list the steps to plot. `f` is only plotted for steps in `nsave`.
- Other surfaces: `irzplt` (a list), or `nrskip=10` for every tenth.
- Smaller files: without `pltvecal`, `pltflux`, `pltstrm` and `pltd='df'`. `noplots='enabled1'` writes no data for plots.
- For your own rays: `rffile` in `&rfsetup` names the file from GENRAY, `eqdskin` in `&eqsetup` the equilibrium.

## Plots

The pages have the order of the old PGPLOT files: for each time step all plots of the first flux surface, then of the second, and so on, and then the radial profiles. See [plot_data.md](../docs/plot_data.md).

The RF power of `iter` comes from the coefficients of the full-wave code and the solution for `f`: 8.95 MW in total. There are no rays in this case.

## Other plots of the same run

The run need not be repeated for these. `cql3d_post.py` draws in the terminal:

```bash
python3 ../../python/cql3d_post.py iter.nc
python3 ../../python/cql3d_post.py contours iter.nc --rho 0.3 --axis energy
python3 ../../python/plot_cql3d.py raytracing.nc --pages geometry,power,contours --surfaces 8 --steps last -o some.pdf
python3 ../../python/plot_cql3d.py iter.nc --pages cuts --species 1 --axis energy --xmax 1000 -o cuts.pdf
python3 ../../python/plot_cql3d.py -h           # all pages and options
```
