# Handoff: what is left to do

State of 2026-12-28, evening: branch `f90-openmp`, version `git_cql3d_261228.3`, up to c[423]. The work on errors, speed, memory, the conversion to Fortran 90 and the iterative solver `it3drv` is finished, and nothing is half done. All commits up to 11c80ba are on GitHub. `master` has none of this work.

**Checked on this version, 2026-12-28:** regression tests, serial and MPI (2 ranks x 5 threads): PASSED. `diffusion_test.py` and `tolerance_test.py`: PASSED. All 38 trial runs end normally. `shared_writes.py`: 0 items.

What changed for users is in [changes_since_251215.md](../doc/changes_since_251215.md).

## For you, in the order I recommend

| # | What | Details |
|---|---|---|
| 1 | **Decide which earlier runs to repeat.** First those with knock-on electrons, `pltprpp="enabled"` and several surfaces: their source was wrong by factors of 2 to 3. Then radial transport and pinch, Ampere-Faraday, neutral beams, and the old iterative solvers | [changes_since_251215.md](../doc/changes_since_251215.md) |
| 2 | **Merge** `f90-openmp` into `master`. Then remove the `git checkout` line in `README.md` | |
| 3 | **Decisions about the physics:** D7 (bounce time), D8 (`fbcur`), D29 and D35 (bootstrap current), D34 (losses). Also whether to add `hibrz` to the netCDF output, where it is missing | [formulation.md](formulation.md), [coverage.md](coverage.md) |
| 4 | **Perlmutter:** build, run the regression tests, find the best layout with `layout_scan.py`, and change the batch scripts. They start 128 ranks x 1 thread, but only as many ranks as there are surfaces get work | makefiles not tried since the conversion |
| 5 | **Binary RF files:** change the writers in TORIC and AORSA | [rdc_binary_format.md](../doc/rdc_binary_format.md) |
| 6 | **What else to remove:** `itsol1`, `achief1`, plots with PGPLOT, unused namelist variables | [dead_code.md](dead_code.md) |
| 7 | **Branch `aocl-blas`:** nothing left to merge. Its measurements are now in `performance.md`, which refers to its commit b9e25a9, so keep the branch or a tag | [performance.md](performance.md), AMD section |
| 8 | **OSX makefile:** there is none at present, a new one is wanted later | |

## For anyone

| # | What | Details |
|---|---|---|
| 9 | **Tests with a pass criterion** for the ITER case, collisions and power balance (1, 8 and 13). The first is ready to run. Knock-on electrons, Ampere-Faraday, CQLP, `vlh`, `vlf`, `relativ="fully"`, beams and restart are in no test with a reference | [coverage.md](coverage.md) |
| 10 | **Small corrections that need no decision:** a warning when `nso=0` turns off the knock-on source (S1) and when `relativ="fully"` ignores `gamafac="hesslow"` (D16); the literal file name `lossfile(k)` (S4); stop instead of dividing by zero in `freyasou` (S6); `pause` in a batch job (S11) | [formulation.md](formulation.md) |
| 11 | **Options that do not work:** ray tracing with one surface, `vlfmod` for electron cyclotron waves, `npskip>1` with `iexcit=0`, `ngauss=9`, `jhirsh=0` with a surface on the axis | [coverage.md](coverage.md) |
| 12 | **`adimeth="enabled"`** gives negative densities in test 3 with D=1 m2/s and steps of 5 ms, with and without a pinch, also before c[421]. It runs with D=0.01 m2/s. Not studied | |
| 13 | **CQLP:** find out why it is so sensitive to rounding. Until then its trial run cannot be a reference. It has no restart either | [formulation.md](formulation.md) |
| 14 | **`chang="noneg"`** depends on the sign of `f`, however small it is, so with strong RF it needs `gmres_tol=1.d-7` (the default then) and about twice the iterations. If it ignored very small values, 1.d-3 might be enough, but results would change, also with `direct` | c[422], `coefwti.f90` |
| 15 | **Help file:** 20 namelist variables that are used are not in `cqlinput_help` | listed in [formulation.md](formulation.md) |
| 16 | **Intel makefile** `makefile_mpi.wsl_intel`: build and run the regression tests | not tried since the conversion |
| 17 | **Speed:** nothing large that is simple is left. Runs with many steps could keep the LU, and machines with more than about 10 cores would gain from threads in the parts that now use one. Plots were not studied | [performance.md](performance.md) |

## Needed from B. Harvey and Yu. Petrov
Also noted in `freya.f90`, `vlf.f90`, `sourceko.f90`, `ampfar.f90` and `README_cql3d_tests`.
- `g128742.00335`, the equilibrium for `cqlinput_nstx_freya`. Another NSTX equilibrium is used in its place.
- A working electron-cyclotron input for `vlfmod`, and trusted runs with knock-on electrons, Ampere-Faraday or pellets.
- Answers on D18, D27, D28 and D33 in `formulation.md`.

## Decisions that stand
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
