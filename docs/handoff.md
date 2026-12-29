# Handoff: what is left to do

State of 2026-12-29: version `cql3d_turbo_261229.5`, up to c[454]. Finished, with nothing half done: the errors in the physics, speed, memory, the conversion to Fortran 90, the iterative solver `it3drv`, the plots, the error handling, the tidy-up (directories, one Makefile, namelists, tools for the terminal, the name CQL3D Turbo), and the beams. Tags mark the last version of the original authors (`compx-251215.2`) and the last one in fixed form (`pre-f90`).

**Checked on this version, 2026-12-29:** regression tests, serial and MPI (2 ranks x 4 threads): PASSED. In their references only `xl` was replaced (c[449]). `tolerance_test.py`, `diffusion_test.py`, `error_test.py`, `terminal_test.py` and `freya_test.py`: PASSED. All 42 trial runs end normally, and give the same `.nc` files as before c[448], bit by bit, serial and MPI, except for `xl`, `rya` with one surface, and the run with `it3drv` (3i). One and ten threads give the same files. `shared_writes.py` and `error_sites.py`: 0 items. Not repeated on the AMD desktop since c[443]. Not run: reading of NIMROD data, `wptrafx` (CQLP), the Intel and Perlmutter builds, and the batch scripts for Perlmutter.

What changed for users is in [changes_since_251215.md](changes_since_251215.md).

## For you, in the order I recommend

| # | What | Details |
|---|---|---|
| 1 | **Decide which earlier runs to repeat.** First those with knock-on electrons, `pltprpp="enabled"` and several surfaces: their source was wrong by factors of 2 to 3. Then radial transport and pinch, Ampere-Faraday, neutral beams, and the old iterative solvers | [changes_since_251215.md](changes_since_251215.md) |
| 2 | **Decisions about the physics:** D7 (bounce time), D8 (`fbcur`), D29 and D35 (bootstrap current), D34 (losses) | [formulation.md](formulation.md) |
| 3 | **Ask the support of GitHub to remove the old commits.** The files of ADAS were taken out of the history on 2026-12-29, but GitHub still gives out an old commit to anyone who knows its hash (tried on that day with 8ac399b) | ask for the removal of cached views and unreferenced commits, because of files that may not be passed on |
| 4 | **Perlmutter:** build, run the regression tests, find the best layout with `layout_scan.py`, and change the batch scripts. They start 128 ranks x 1 thread, but only as many ranks as there are surfaces get work | builds `perlmutter-gnu` and `perlmutter-intel` not tried since the conversion |
| 5 | **Binary RF files:** change the writers in TORIC and AORSA | [rdc_binary_format.md](rdc_binary_format.md) |
| 6 | **Convert your input files** with `python/update_cqlinput.py`. Inputs made with `cql3dui` of CompX need it too, and converted ones do not work in CQL3D-m or the original code | [changes_since_251215.md](changes_since_251215.md) |
| 7 | **Build for OSX:** there is none at present, one is wanted later: a file `make/osx.mk`, like `make/mpi.mk`. It needs only a Fortran compiler, netCDF-Fortran, OpenBLAS and MPI now, no PGPLOT or X11 | |

## For anyone

Numbers that are missing were done.

| # | What | Details |
|---|---|---|
| 8 | **Tests with a pass criterion** for the ITER case, collisions and power balance (1, 8 and 13). The first is ready to run. Knock-on electrons, Ampere-Faraday, CQLP, `vlh`, `vlf`, `relativ="fully"` and restart are in no test with a reference | [coverage.md](coverage.md) |
| 10 | **Options that do not work:** `vlfmod` for electron cyclotron waves, `ngauss=9`, `jhirsh=0` with a surface on the axis | [coverage.md](coverage.md) |
| 11 | **`adimeth="enabled"`** gives negative densities in test 3 with D=1 m2/s and steps of 5 ms, with and without a pinch, also before c[421]. It runs with D=0.01 m2/s. Not studied | |
| 12 | **CQLP:** find out why it is so sensitive to rounding. Until then its trial run cannot be a reference. It has no restart either | [formulation.md](formulation.md) |
| 13 | **`chang="noneg"`** depends on the sign of `f`, however small it is, so with strong RF it needs `gmres_tol=1.d-9` (the default then) and about twice the iterations. If it ignored very small values, 1.d-3 might be enough, but results would change, also with `direct` | c[422], `coefwti.f90` |
| 15 | **Intel:** build with `BUILD=intel` and run the regression tests | not tried since the conversion |
| 16 | **Speed:** nothing large that is simple is left. Runs with many steps could keep the LU, and machines with more than about 10 cores would gain from threads in the parts that now use one. Small routines of other files that `impavnc0` calls (probably `bsl` and `bsu`) could be moved into it: inlining them by link-time optimization saved 5-8% in test 3 with 10 steps on AMD | [performance.md](performance.md) |
| 17 | **Radial transport with `radcoord="polflx"` or `"sqpolflx"` is wrong,** with only a warning: `rz`, `rrz`, `radmin` and `drp5` are then 0 to 1, not cm, so D is too large by about the square of the minor radius in cm. With `"sqarea"`, `"sqvol"` and `"rminmax"` D is wrong by 10 to 80% in test 3. A trial on 2026-12-29 took these radii from the toroidal flux for every `radcoord` (`eqrhopsi`, `tdrmshst`, `losstor`): the same surfaces then give the same result to 2e-4 for each name, and `"sqtorflx"` does not change. Not in the code: test 7 has `"sqarea"` with transport, so its references would change. With `eqsource="miller"`, `h_r` of the last surface is taken at the wrong radius (`radmin` is not `rhomax` there), which matters only with transport and `f_bc_out` of 0 or more | `tdrmshst.f90`, `eqrhopsi.f90` |

## Needed from B. Harvey and Yu. Petrov
Also noted in `vlf.f90`, `sourceko.f90`, `ampfar.f90` and `README_cql3d_tests`.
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
- **Checking:** build and test only `BUILD=mpi`, against `BUILD=serial`.
- **Priority for speed:** ITER-type runs with 1 step and plots off.
- **Changes by the original authors** are ported by hand, with `to_f90.py`. Then `error_sites.py` shows which `stop` and `write` to convert.
- **Namelists:** a variable that has no effect, or that another one decides, is removed. An old input stops with a list, and `update_cqlinput.py` converts it (2026-12-29). Kept on purpose, since each has a real choice in some mode: `efiter`/`efswtch`, `noncntrl`, `tmdmeth`, `meshy`/`soln_method`, `psimodel`, `jfl`/`knockon`, `locquas`/`qsineut`, `bootst`/`jhirsh`/`ampfadd`, `netcdfvec*`.
- **Tools for the terminal** show this code only, not the output of CQL3D-m (2026-12-29).
- **Beams:** one model of the stopping, Janev times the factor of Suzuki, no ADAS and no `iexcit`; no birth points from NUBEAM; large errors at high Zeff are accepted (2026-12-29). See [formulation.md](formulation.md).
- **Errors:** all input errors are reported before the run stops, a failed read of input data stops the run, and warnings are listed at the end (2026-12-29).

## Before changing the code
- **Do not push or merge from a clone made before 2026-12-29, 13:05,** unless it was reset to the new `master` afterwards. The history was rewritten without `adas_dir` (ADAS data, which may not be passed on), so all commits since 2018 have other hashes. Such a clone would bring the files back: make a new one. The hashes in these documents are the new ones.
- `CLAUDE.md` has the build, the checks, and the rules for MPI and threads.
- **Make a baseline first:** build the present commit and keep the output of `trial_runs.py`. No such output is stored.
- **Not in git:** the ITER input, `sample_data/iter_sn2` (6.6 GB, in `.gitignore`; it can be made from TORIC's `sample_data/toric_iter_maxwellian`: the files `du0u0_input_1` and `_2`, and `ips-eqdsk.geq` as `eqdsk`. Since c[451] the sign of `F` in it does not have to be changed. `run_cases.py` then uses `examples/iter/cqlinput`), and the equilibrium that stands in for `g128742.00335`, `~/codes/plasma_state/geq2ps/g104403.nstx`. Without them the trial runs `iters` and `beam` fail.
