# Handoff

State of 2026-12-28: branch `f90-openmp`, version `git_cql3d_261228.3`, up to c[422]. The work on speed, memory, the conversion to Fortran 90 and the iterative solver `it3drv` is finished, and nothing is half done. Regression tests pass (serial, and MPI 2 x 5). The commits after 954e5d1 are not pushed. The branch is not merged: `master` has none of this work.

## To do, in the order I recommend

| # | What | Who | Details |
|---|---|---|---|
| 1 | **Repeat earlier knock-on runs** that had `pltprpp="enabled"` and more than one flux surface. Their source was wrong after the first plot, by factors of 2 to 3 on some surfaces | user | fixed in c[401] |
| 2 | **Merge** into `master`. Then remove the `git checkout` line in `README.md` | user | `aocl-blas` was merged into `f90-openmp` on 2026-12-28 |
| 2a | **AMD machine:** build with `BLAS=aocl` and with OpenBLAS, run the regression tests, and time `lu_method="grid"` with 8 and 16 threads | user | [performance.md](performance.md), AMD section |
| 3 | **Binary RF files:** change the writers in TORIC and AORSA | user | [rdc_binary_format.md](../doc/rdc_binary_format.md) |
| 4 | **Perlmutter:** build, run the regression tests, and change the batch scripts. They start 128 ranks x 1 thread, but only as many ranks as there are surfaces get work | user, on Perlmutter | makefiles not tried since the conversion |
| 5 | **Intel makefile** `makefile_mpi.wsl_intel`: build and run the regression tests | anyone | not tried since the conversion |
| 6 | **Decide:** D7, D8, D29, D34 and D35; `hibrz`, which is missing in the netCDF output; what else to remove | user | [formulation.md](formulation.md), [coverage.md](coverage.md), [dead_code.md](dead_code.md) |
| 7 | **Tests with a pass criterion** for the ITER case, collisions and power balance (1, 8 and 13). The first is ready to run | anyone | [coverage.md](coverage.md) |
| 8 | **Options that do not work**, such as ray tracing with one surface, `npskip>1` with `iexcit=0`, `ngauss=9`, and `vlfmod` for electron cyclotron waves | anyone | [coverage.md](coverage.md) |
| 9 | **CQLP:** find out why its trial run is so sensitive to rounding. Until then it cannot be a reference | anyone | [formulation.md](formulation.md) |
| 10 | **Speed:** nothing large that is simple is left. With radial diffusion, use `it3drv` with longer time steps than with splitting and `chang="enabled"` (`gmres_tol` is then 1.d-3 by default) | | [performance.md](performance.md) |
| 10a | **`adimeth="enabled"`** gives negative densities in test 3 with D=1 m2/s and steps of 5 ms, with and without a pinch, also before c[421]. It runs with D=0.01 m2/s. Not studied | anyone | c[421] |
| 10b | **`chang="noneg"`** depends on the sign of `f`, however small it is, so with strong RF it needs `gmres_tol=1.d-7` (the default then) and about twice the iterations. `chang="enabled"` does not. If `"noneg"` ignored very small values, 1.d-3 might be enough, but results would change, also with `direct` | anyone | c[422], `coefwti.f90` |
| 10c | **Remove `ilut`?** `lu` does all it does, faster and for several species. `ilut` makes the serial references for tests 3i, 5i and 7i, and they are an independent check: test 5i found an error in a draft of c[422] that `tolerance_test.py` missed. Removing it takes `ilut.f`, parts of `impavnc0` and `it3dalloc`, and `droptol`, `lfil`. The present references can stay | user decides | |
| 11 | **OSX makefile:** there is none at present, a new one is wanted later | user | |

## Needed from B. Harvey and Yu. Petrov
Also noted in `freya.f90`, `vlf.f90`, `sourceko.f90`, `ampfar.f90` and `README_cql3d_tests`.
- `g128742.00335`, the equilibrium for `cqlinput_nstx_freya`. Another NSTX equilibrium is used in its place.
- A working electron-cyclotron input for `vlfmod`, and trusted runs with knock-on electrons, Ampere-Faraday or pellets.
- Answers on D18, D27, D28 and D33 in `formulation.md`.

## Decisions that stand
- **Solvers:** only `lu_method="grid"` and `"lapack"`, no other solver libraries, and no single precision in the LU.
- **`it3drv`:** no coarser radial grids for the preconditioner, since very strong radial diffusion is an edge case (2026-12-28). See [performance.md](performance.md) for when they would help.
- **Pinch:** it holds each general species at its own initial density, since it is used to keep a measured profile (2026-12-28). See `pinch` in `cqlinput_help`.
- **Serial build:** its defaults stay `lapack` and `ilut`, since it makes the reference results.
- **Options:** Ampere-Faraday, the iterative solvers, CQLP and the simplified or external RF models must keep working, tested or not.
- **Checking:** build and test only the gfortran MPI makefile, against the serial gfortran build.
- **Priority for speed:** ITER-type runs with 1 step and plots off.
- **Changes by the original authors** are ported by hand, with `to_f90.py`.

## Before changing the code
- `CLAUDE.md` has the build, the checks, and the rules for MPI and threads.
- **Make a baseline first:** build the present commit and keep the output of `trial_runs.py`. No such output is stored.
- **Not in git:** the ITER input, `sample_data/iter_sn2` (6.6 GB), and the equilibrium that stands in for `g128742.00335`, `~/codes/plasma_state/geq2ps/g104403.nstx`. Without them the trial runs `iters` and `beam` fail.
