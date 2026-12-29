# Handoff: what is left to do

State of 2026-12-28, night: version `git_cql3d_261228.5`, up to c[431]. `master` has everything, also the removal of `itsol1`, `achief1` and PGPLOT (c[424]-c[429], branch `remove-pgplot`). The work on errors, speed, memory, the conversion to Fortran 90, the iterative solver `it3drv` and the plots is finished, and nothing is half done. The fixed-form code that `master` had before is commit f4868a9.

**Checked on this version, 2026-12-28:** regression tests, serial and MPI (2 ranks x 2 threads): PASSED. `diffusion_test.py` and `tolerance_test.py`: PASSED. All 40 trial runs end normally. `shared_writes.py`: 0 items.

What changed for users is in [changes_since_251215.md](../doc/changes_since_251215.md).

## For you, in the order I recommend

| # | What | Details |
|---|---|---|
| 1 | **Decide which earlier runs to repeat.** First those with knock-on electrons, `pltprpp="enabled"` and several surfaces: their source was wrong by factors of 2 to 3. Then radial transport and pinch, Ampere-Faraday, neutral beams, and the old iterative solvers | [changes_since_251215.md](../doc/changes_since_251215.md) |
| 2 | **Decisions about the physics:** D7 (bounce time), D8 (`fbcur`), D29 and D35 (bootstrap current), D34 (losses). Also whether to add `hibrz` to the netCDF output, where it is missing | [formulation.md](formulation.md), [coverage.md](coverage.md) |
| 3 | **Perlmutter:** build, run the regression tests, find the best layout with `layout_scan.py`, and change the batch scripts. They start 128 ranks x 1 thread, but only as many ranks as there are surfaces get work | makefiles not tried since the conversion |
| 4 | **Binary RF files:** change the writers in TORIC and AORSA | [rdc_binary_format.md](../doc/rdc_binary_format.md) |
| 5 | **What else to remove:** unused namelist variables, 13 more since the plots are gone. And the older plot scripts (`cqlp_plots.py`, `plot_CQL3D_nc*.py`, `cql3d_plot_elecfld_*.py`, `plots_f.py`), if `plot_cql3d.py` does all you need | [dead_code.md](dead_code.md) |
| 6 | **Branch `aocl-blas`:** nothing left to merge. Its measurements are now in `performance.md`, which refers to its commit b9e25a9, so keep the branch or a tag | [performance.md](performance.md), AMD section |
| 7 | **OSX makefile:** there is none at present, a new one is wanted later. It needs only a Fortran compiler, netCDF-Fortran, OpenBLAS and MPI now, no PGPLOT or X11 | |

## For anyone

| # | What | Details |
|---|---|---|
| 8 | **Tests with a pass criterion** for the ITER case, collisions and power balance (1, 8 and 13). The first is ready to run. Knock-on electrons, Ampere-Faraday, CQLP, `vlh`, `vlf`, `relativ="fully"`, beams and restart are in no test with a reference | [coverage.md](coverage.md) |
| 9 | **Small corrections that need no decision:** a warning when `nso=0` turns off the knock-on source (S1) and when `relativ="fully"` ignores `gamafac="hesslow"` (D16); the literal file name `lossfile(k)` (S4); stop instead of dividing by zero in `freyasou` (S6); `pause` in a batch job (S11) | [formulation.md](formulation.md) |
| 10 | **Options that do not work:** `vlfmod` for electron cyclotron waves, `npskip>1` with `iexcit=0`, `ngauss=9`, `jhirsh=0` with a surface on the axis | [coverage.md](coverage.md) |
| 11 | **`adimeth="enabled"`** gives negative densities in test 3 with D=1 m2/s and steps of 5 ms, with and without a pinch, also before c[421]. It runs with D=0.01 m2/s. Not studied | |
| 12 | **CQLP:** find out why it is so sensitive to rounding. Until then its trial run cannot be a reference. It has no restart either | [formulation.md](formulation.md) |
| 13 | **`chang="noneg"`** depends on the sign of `f`, however small it is, so with strong RF it needs `gmres_tol=1.d-7` (the default then) and about twice the iterations. If it ignored very small values, 1.d-3 might be enough, but results would change, also with `direct` | c[422], `coefwti.f90` |
| 14 | **Help file:** 19 namelist variables that are used are not in `cqlinput_help` | listed in [formulation.md](formulation.md) |
| 15 | **Intel makefile** `makefile_mpi.wsl_intel`: build and run the regression tests | not tried since the conversion |
| 16 | **Speed:** nothing large that is simple is left. Runs with many steps could keep the LU, and machines with more than about 10 cores would gain from threads in the parts that now use one. | [performance.md](performance.md) |
| 17 | **`xl` in the .nc file is shifted by one point** relative to `fl`: `netcdfrw2` writes `xlm` from index 0, `fl` starts at 1. `plot_cql3d.py` corrects it. Other scripts that plot `fl` against `xl` are wrong by one mesh point. Correcting it changes the file, so also the reference results | `netcdfrw2.f90`, search `'xl'` |
| 18 | **Plots of X-ray spectra and fusion power at steps `nplt3d`:** the file has them for the first and last step only. The `.ps` file had them | [plot_data.md](../doc/plot_data.md) |

## Needed from B. Harvey and Yu. Petrov
Also noted in `freya.f90`, `vlf.f90`, `sourceko.f90`, `ampfar.f90` and `README_cql3d_tests`.
- `g128742.00335`, the equilibrium for `cqlinput_nstx_freya`. Another NSTX equilibrium is used in its place.
- A working electron-cyclotron input for `vlfmod`, and trusted runs with knock-on electrons, Ampere-Faraday or pellets.
- Answers on D18, D27, D28 and D33 in `formulation.md`.

## Decisions that stand
- **Plots:** the code writes only data, all in the main `.nc` file and nothing twice; `plot_cql3d.py` makes the plots. No optional build with PGPLOT. Plots without netCDF output are an error. The order of the pages is that of the old `.ps` files: time step, then flux surface, then radial profiles. `f` in jet with contour lines; no text of `cqlinput` (2026-12-28).
- **Solvers:** only `lu_method="grid"` and `"lapack"`, no other solver libraries, and no single precision in the LU.
- **`it3drv`:** no coarser radial grids for the preconditioner, since very strong radial diffusion is an edge case (2026-12-28). See [performance.md](performance.md) for when they would help.
- **Pinch:** it holds each general species at its own initial density, since it is used to keep a measured profile (2026-12-28). See `pinch` in `cqlinput_help`.
- **Serial build:** `lu_method` stays `lapack` there, since it makes the reference results. `ilut` was removed for all builds (2026-12-28, c[423]).
- **Options:** Ampere-Faraday, the iterative solvers, CQLP and the simplified or external RF models must keep working, tested or not.
- **Checking:** build and test only the gfortran MPI makefile, against the serial gfortran build.
- **Priority for speed:** ITER-type runs with 1 step and plots off.
- **Changes by the original authors** are ported by hand, with `to_f90.py`.

## Before changing the code
- `CLAUDE.md` has the build, the checks, and the rules for MPI and threads.
- **Make a baseline first:** build the present commit and keep the output of `trial_runs.py`. No such output is stored.
- **Not in git:** the ITER input, `sample_data/iter_sn2` (6.6 GB, in `.gitignore`), and the equilibrium that stands in for `g128742.00335`, `~/codes/plasma_state/geq2ps/g104403.nstx`. Without them the trial runs `iters` and `beam` fail.
