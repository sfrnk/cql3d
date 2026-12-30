# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

CQL3D Turbo is a bounce-averaged, multi-species, collisional/RF-quasilinear Fokker-Planck code for toroidal plasmas (2D in momentum, 1D in generalized radius), a modified version of CQL3D by R.W. Harvey and Yu.V. Petrov (CompX). It is free-form Fortran 90, all in `src/`: data modules `*_m.f90`, and one main subroutine per file, each in a module `<file>_mod`. Until 2026-12-28 it was fixed-form Fortran 77 with common blocks (tag `pre-f90`; the last version of CompX has the tag `compx-251215.2`). Changes from the original authors must be ported by hand; `python/dev/to_f90.py` converts their files first.

Directories: `src/`, `make/` (compiler settings), `exec/` and `obj/<build>/` (not in git), `python/` (for users), `python/dev/` (for developers), `docs/`, `examples/`, `00_Cql3d_Regression_Tests/`, `archived_docs/` (old notes, do not update). File names below without a directory are in `src/`.

## Build

Requires netCDF-Fortran, and OpenBLAS for the MPI version. PGPLOT and X11 are not needed any more (removed on 2026-12-28).

```bash
make                                 # lists builds and options
make -j8 cql3d                       # MPI and threads, gfortran + Open MPI -> exec/xcql3d_mpi
make -j8 cql3d BUILD=serial          # serial, gfortran -> exec/xcql3d_serial
make -j8 cql3d DEBUG=1               # bounds checks -> exec/xcql3d_mpi_debug
source /opt/intel/oneapi/setvars.sh && make -j8 cql3d BUILD=intel    # in a separate shell
```

- `make/<BUILD>.mk` only sets compiler, flags and libraries. `make/common.mk` has the source list, the rules and the options. A new file goes in `SOURCES` there, once; the order does not matter (`make/moddep.py` finds the module dependencies). `perlmutter-gnu` and `perlmutter-intel` are for Perlmutter (NERSC), with batch scripts in `make/perlmutter/`. There is no build for OSX at present.
- Options on the command line: `DEBUG=1`, `BLAS=openblas|aocl|mkl|system|reference`, `OPENMP=0|1`, `OPTIMIZE=`. After a change of options everything is compiled again. The serial build defaults to `reference` and no threads, which gives the reference results; the MPI ones use OpenBLAS (LibSci on Perlmutter) and threads. No other library is needed for the solvers. `BLAS=aocl` takes AMD's libraries in `AOCLROOT`, compiled by `make/build_aocl.sh`; with `lu_method="grid"` it is no faster than OpenBLAS, and test 3i (`it3drv`) crashed with it, with 8 and 10 threads. Other compilers (gfortran 14, flang 20, AOCC) bring nothing, see `docs/performance.md`.
- `KERNFLAGS` in `make/<BUILD>.mk` are flags for `urfkern.f90` only. On Intel they are `-mtune=haswell`: with `-march=native` alone gfortran 11 does not use gather instructions there.
- The Intel builds (`intel`, `perlmutter-intel`) have not been tried since the conversion to modules and threads.
- **Perlmutter:** `module load cpu python`, once `make/build_openblas.sh`, then `make -j8 cql3d BUILD=perlmutter-gnu`. Never LibSci: its LU gives wrong results when threads call it. Run the tests inside a Slurm job (the scripts then use `srun`), with `--fc ftn` where a test compiles. Fastest is one rank with a thread for each surface and `OMP_PROC_BIND=spread`, see `docs/perlmutter.md`.
- Unresolved symbols fail the link. A missing `use ..., only:` for a routine shows only there.
- Reals must be promoted to 8 bytes (`-fdefault-real-8`, or `-real-size 64` for ifx): literals such as `1.e-3` have no kind.
- `BUILD=mpi` compiles all files with `-O3`. Do not use `-Ofast`: `tau`, `dtau` and `f` change with it.
- Keep `-fp-model precise -heap-arrays` for ifx (without them at `-O3`, currents in regression test 5 were wrong by 10-20%).

## Run and test

The executable takes no arguments. It reads the namelist file `cqlinput` and any files it names (eqdsk, ray data) from the current directory, and writes `<mnemonic>.nc` there. `python3 python/plot_cql3d.py <mnemonic>.nc` makes all plots, in one PDF; `python/cql3d_pre.py` shows in the terminal what a `cqlinput` will give, and `python/cql3d_post.py` the results. MPI executables run with any number of ranks, also one, and `OMP_NUM_THREADS` threads per rank (one if not set). Threads need much less memory than ranks. With Open MPI add `--bind-to none`, or all threads of a rank share one core. Data for impurity radiation is looked up in the run directory (`./ADPAK_data/`), so link it in when a case needs it.

**What to verify:** build and test only `BUILD=mpi`, and compare it with the result of `BUILD=serial`. Do not build or test the Intel and Perlmutter builds unless asked: checking every compiler has cost a lot of time.

The cases are in `00_Cql3d_Regression_Tests/`, described in `README_cql3d_tests`. `make test` runs and checks them. `make check` (about 2 minutes) runs these and all other tests below that say PASSED or FAILED, and the checks of the source. In two steps:

```bash
python3 python/dev/run_cases.py --exe exec/xcql3d_mpi --np 2 --threads 5 --out DIR    # serial without --np; --cases 1.0,2,6 for some
python3 00_Cql3d_Regression_Tests/check_results.py DIR                         # PASSED or FAILED against the references
python3 python/dev/compare_nc.py A.nc B.nc --ignore version                         # two outputs, exact
```

- Each case takes seconds. The ray data for test 4 is in `rays_test4.zip`; test 7 is three runs in sequence. Cases 7i, 3i and 5i are tests 7, 3 and 5 with an iterative solver. Only if asked for: 1.1 (test 1.0 with other time steps) and 5t (test 5 with `it3drv`, two species, no reference).
- `python3 python/dev/diffusion_test.py --exe exec/xcql3d_mpi` (40 s) compares radial transport, split and `it3drv`, with a 1D diffusion equation, for each boundary condition at the edge (`f_bc_out`), and for one and two general species, and checks that the pinch holds the density, and that poloidal and toroidal flux as `radcoord` give the same result. Run it after changing `td*tr*`, `tdrz`, `eqrhopsi`, `trans.h`, `it3dlu`, `it3dcrs` or the v=0 equation in `impavnc0`.
- `python3 python/dev/tolerance_test.py --exe exec/xcql3d_mpi` (45 s) compares `it3drv` at its default `gmres_tol` with 1.d-12 in tests 3, 5 and 7. Run it after changing `it3dlu` or `it3dcrs`, and also test 5i against the references: an error that is the same with any `gmres_tol` shows only there. ITER alone is not enough: it uses `chang="enabled"`, while `"noneg"` and `ineg="enabled"` react to the sign of `f`, so to the smallest errors.
- No regression test covers Ampere-Faraday, CQLP, `vlh`/`vlf`, the fully relativistic operator, knock-on electrons or restart. `python/dev/trial_runs.py` runs these too, several at once (about half a minute). It checks the regression tests against the references, and runs that solve the same equations in another way (table `SAME`) against the regression test. The others it only compares with the output of an earlier run (`--against DIR`). Its runs `plot*` switch on all data for plots and also run `plot_cql3d.py`: use them after changing `pltfile.f90`, the script, or the content of the `.nc` file. For a run with a known answer, add it to `SAME`; see `docs/coverage.md`.
- `python3 python/dev/error_test.py --exe exec/xcql3d_mpi --np 2 --threads 2 --obj obj/mpi` (5 s) has runs that must fail: exit status 1, one message, no rank left, earlier steps in the `.nc` file. Run it after changing `error_m`, `mpi_stop`, input checks or the reading of files.
- `python3 python/dev/terminal_test.py DIR` (half a minute) compares what `cql3d_pre.py` shows with the runs in `DIR` (for example of `trial_runs.py`), and draws all plots of both programs, for `trial_runs.py` those of the runs in `DRAW` (`--all` for all). Run it after changing `aindflt`, `aindfpa`, `ainsetva`, `profiles`, `tdxinitl`, `micxinit`, `eqorbit`, a default, or one of these programs.
- `python3 python/dev/freya_test.py --exe exec/xcql3d_mpi --obj obj/mpi` (15 s) tests the beams: random numbers, cross sections, attenuation, the same birth points for all ranks and threads, and that ranks do not follow copies of the same particles. Run it after changing `fr*`, `freya*`, `zfreya` or `nbstop`.
- `python3 python/dev/layout_scan.py --exe EXE --grid 300x600x60` finds the fastest number of ranks and threads for a machine and grid. Nothing else may run at the same time.
- To compare MPI builds exactly after changing loops, build old and new with `-ffp-contract=off`: fused multiply-adds change rounding. If results change for no visible reason, look for a variable without a value with `valgrind --track-origins=yes` on the serial build (a few minutes for one step).
- A completed run prints `>>> END OF CQL3D PROGRAM <<<`, and before it a list of all warnings. The present references are `test_results_261229.zip`; that of 5i is the output of test 5 (direct solver), to keep it independent of GMRES. A change that should not affect results must give bitwise identical serial `.nc` files; serial and MPI agree to roundoff. One and ten threads must give bitwise identical files; repeat it a few times, since races show only sometimes.

## MPI and threads

There is one source for serial and MPI. The MPI build compiles `mpi_m.f90`, the serial one `mpi_none.f90`, the same module for one rank.

- All MPI calls are in `mpi_m` (`mpi_share_*`, `mpi_send_r`, `mpi_sum_r`, ...). Only the master thread may call them, outside of parallel regions. The one exception is `mpi_stop`, which `run_error` calls from any thread, since nothing follows it.
- Output goes inside `if (lroot)` (rank 0). `if (lserial)` is for messages that only the serial version prints.

Work is distributed over flux surfaces, and over rays for the damping and the QL coefficients of RF. Each surface belongs to one rank (`ownsurf.f90`): `iowner(ll)`, and a contiguous block `l1own:l2own` per rank. Rank 0 owns all surfaces for CQLP.

- The owner alone computes the coefficients, solves for `f` and does the power diagnostics. Only it has `cal`...`cfl`, `eal`, `ebl`, `scal`, `di`, `dj`, `fxsp`, `source`, `ss`, `ssy`, `ssyy`, `tot` and `rdcb`...`rdcf` for that surface: they are allocated for `l1own:l2own` only (`ownalloc`). Test `lown_`, set by `tdnflxs`, before using them.
- `f` and the small arrays are complete on all ranks after `own_gthr` and `own_diag` in `tdchief`. New state computed by the owner has to be added there. For plot data and flux output rank 0 borrows coefficients with `own_swap`.
- Arrays of an option that is off have one surface or none (`lgone(l)`, `lspas_`). A build with `-fsanitize=address` finds uses of data that a rank does not have.

Beam particles are divided too, over all ranks and threads, in batches (`frpart.f90`). Random numbers come from the number of the particle (`rstart`), never from the rank, thread or the particle before, and each particle writes only its own column of an array, which `part_collect` checks. Sums are made afterwards, in the order of the particles.

The threads of a rank divide its surfaces or rays (`!$omp do` loops in `tdchief`, `it3dlu`, `it3dcrs`, `urf*`, `sigv`, `rdc_multi`, `tdsxr0`, `tdnpa0`, `tdtrsweep`). CQLP and `adimeth="enabled"` use one thread in the time step.

- What each thread needs for itself is `threadprivate` in the data modules: the current surface (`surf_m`), work arrays (`work_m`, allocated in `workalloc`) and others. At the start of a parallel region these are undefined, so call `tdnflxs` first. After it, the master thread has some surface: select a definite one.
- Below such a loop do not use a blanket `save`, a value in a declaration (it implies `save`) or `data` for anything that changes, and write to shared arrays only for the thread's own surface or ray.
- **Run `python3 python/dev/shared_writes.py` after changing anything there.** It lists what threads would share by mistake and must print "0 items"; exceptions are entered in its table `ACCEPT` with the reason.
- The coefficients `cal`...`cfl`, `eal`, `ebl`, `scal`, `di`, `dj`, `fxsp` are kept for one surface per thread, unless `ownalloc` finds that an option needs them later. Their last index is `lcof_`, `ldj_` or `lfxsp_`, not `l_`. A new use outside of the solve of the same surface needs a new condition in `ownalloc`.
- Parallel regions must have `nthreads` threads or one (`if` clause), else OpenMP loses the threadprivate data. OpenBLAS takes a global lock in every call: no small `dgemm` in threads.

## Errors and warnings

All go through `error_m.f90`; its first lines say what each routine does. There is no `stop` in the code. Exceptions with `error stop`: `timers_m` (which `error_m` uses) and `lu_grid` (also built alone).

- `call run_error('routine','text')` ends all ranks with exit status 1. It may be called from any rank and thread. Do not put it inside `if (lroot)` or print before it: rank 0 prints a message that all ranks have, and another rank its own.
- For mistakes in `cqlinput`: `input_error` in `ainsetpa`, `ainspec`, `ainsetva` and `frset` counts the error and goes on, so that all are reported; `input_check` then stops. Use `input_stop` if the next checks would not be safe, for example when a size limit is exceeded.
- `call warn('routine','text'[,'numbers'])`. The first text is the key: it is printed once, and listed at the end of the run. Numbers that change go in the third argument, which is printed five times.
- Messages say what is wrong and what to set, with the names of `cqlinput`. `txt(x)` turns numbers into text.
- **Files:** open input with `open_old`, or `iostat=` and `run_error`. Read netCDF with `nc_dim`, `nc_var`, and `nc_check(istatus,ncid,vid)` after each `NF_GET`. For a variable that older files do not have, test `NF_INQ_VARID` and `warn`. In output files use `nc_outdim`, `nc_outvar`, `ncvdef2`, `ncvpt_*` (`netcdfrw2`), which check themselves. `check_err(istatus,'text')` is for the rest. Failures in `pltfile` are only warnings.
- **`allocate` without `stat=`**: the run then stops with file and line. An array that is allocated in a routine called more than once needs `if (.not.allocated(x))`.
- **Run `python3 python/dev/error_sites.py` after adding or porting code.** It lists what does not follow these rules, with what to use instead, and must print "0 items"; exceptions are in its table `ACCEPT` with the reason.

## Architecture

**Control flow.** `a_cqlp.f90` (main) -> `abchief` -> `tdchief`, which holds the whole run: read `setup0`, initialize, then the time-step loop (label 10 to `go to 10`). Each step does NBI (`frnfreya`), RF (`urfchief`), the velocity-space solve for each surface (`achiefn`), optional electric field iteration (`eflditer`) or Ampere-Faraday iteration (`ampf*`), radial transport (`tdtransp`), then diagnostics and netCDF output, with the data for plots.

- `tdinitl` does the initialization, also for one flux surface (`lrzmax=1`).
- **Plots:** `pltfile.f90` writes data for plots to the main `.nc` file, in variables `plt_*`, and `plot_cql3d.py` draws them. `pltf_def` defines the variables (called in `netcdfrw2(0)`), then `pltf_init` (once), `pltf_surf` (one surface, all ranks call it), `pltf_prof` and `pltf_hist` write them. Decisions of the user: everything in the main file, nothing twice (`f` at other steps comes from `netcdfshort` and `nsave`), and a run with plots but without netCDF output stops. The pages keep the order of the old PGPLOT files (time step, all pages of each flux surface, then radial profiles; `SURFACE` and `PROFILES` in the script), `f` is drawn in jet with contour lines, and `cqlinput` is not plotted. Variables and rules: `docs/plot_data.md`.
- `achiefn.f90` advances one surface in parts, which `tdchief` calls: `achief_time` (time step, for all surfaces first), `achief_solve(kopt)`, `achief_scale`, `achief_power` and `achief_diag`. `achief_solve` does sources (`sourcee`), collisional coefficients (`cfpcoefc`, which calls `cfpcoefn`, or `cfpcoefr` for the fully relativistic operator), then `impavnc0`, which builds and solves the implicit matrix (`exsweep` is the operator-splitting alternative, `implct="disabled"`). `kopt=3` is for the Ampere-Faraday iteration.
- Several routines work on all pitch angles of one row at a time, so that loops vectorize: `ninept` (`impavnc0`) has the coefficients of inner points and must agree with the code for the boundary rows there; `fluxrow` (`diagentr`) must agree with `gfi` and `gfu`. `micxtab` sets the mesh tables that do not depend on the surface, before the threaded loop over `micxinil`.
- `soln_method` selects the solver in `impavnc0`: `direct` (LU per surface; `lu_method` `grid`, the sparse `lu_grid.f90` through `lusp.f90`, or `lapack`, the original banded LU), or GMRES with `itsol` (per surface), `it3dv` (all surfaces at once), or `it3drv` (all surfaces including radial transport, with terms from `tdtranspn`). GMRES is in `it3dlu.f90`, with an LU for each surface as preconditioner. `tdchief` calls it after the loop over surfaces, for each general species in turn (`it3dall`); with `it3drv` each iteration starts from a coarse solution for all surfaces (`it3dcrs.f90`); it stops by an estimate of the error (`it3derr`), since the residual can be far too small. `gmres_tol` is 1.d-3 by default for `it3drv` (1.d-9 with `chang="noneg"`), else 1.d-5. Convergence with the coarse solution is confirmed without it, since it can make the preconditioner almost singular and hide an error (c[448]). Do not "clean" tiny negative values of `f` in the solver: they are real, and `chang="noneg"` gives other results without them. The default of `lu_method` (`"auto"`) is `grid` in the MPI build, and `lapack` in the serial build, for the reference results. `lusp.f90` uses LAPACK for a matrix in which `lu_grid` finds only very small pivots; this has only happened when forced in a test. Except with `it3drv`, transport is done by splitting in `tdtransp`.
- **RF from ray data:** `urfchief` calls `urfdamp0`, which goes along all rays once in each step (`urfpass`). At each element `urfkern` calculates the kernel, which gives the damping, as a sum with weights that `urfwgt` makes once per surface from `f`, and is added to `urfb`, `urfc` with the power that arrives there. `urfel_m` has the types: element (`relem`), and plan (`urfplan`): which elements each ray will probably need, and the batches of rays. Batches must depend on the case only, never on the number of threads, and are added in fixed order. After changing the ray data set the plans back (`urfnew` in `urfchief`). `python/dev/bench/urf_kernel.f90` measures the inner loop; `docs/performance.md` says why it is close to the limit.
- `lu_grid.f90` takes the order of elimination from the grid. If the numbering of the unknowns in `impavnc0` changes, `lgrorder` must follow. The far tail of `f` is many decades below its maximum, so no single precision, and no row exchanges without need: judge a solver point by point in `f` (`python/dev/bench/lu_accuracy.f90`), not by the largest difference.

**Tools for the terminal.** `cql3d_post.py` takes its data from the page functions of `plot_cql3d.py`, so terminal and PDF show the same numbers; change them there. `cql3d_input.py` builds meshes, equilibrium and profiles from a `cqlinput` like the code does, and is what `cql3d_pre.py` shows. It reads names, sizes and defaults from `src/*.f90` at run time, but formulas are written again in Python: a change of `profiles`, `micxinit` or `eqorbit` must also be made there. `termplot.py` is from TORIC (`tools/python`), with gaps in curves added.

**CQL3D and CQLP modes share the code.** With `cqlpmod="enabled"` the code solves along the magnetic field line on one flux surface, without bounce averaging. The same arrays are used, but the spatial index runs over distance along the field instead of radius, and `lrors` is `ls` instead of `lrz`. Check which mode a routine is used in before changing how it uses `l_`.

**Current-surface state is global, for each thread.** `tdnflxs(ll)` sets `l_` (index of the surface being solved), `lr_` (its index on the full radial mesh), `lmdpln_`, and per-surface values such as `itl`, `itu`, `iyh`, `n`. Most routines use these implicitly, so call `tdnflxs` in any new loop over surfaces. The distribution function is `f(i,j,k,l_)`: pitch angle, momentum, general species, surface.

**Shared data** is in the modules `*_m.f90`: `param_m` (size limits, version, kinds), `input_m` (namelists), `mesh_m`, `surf_m`, `species_m`, `equil_m`, `dist_m`, `fpcoef_m`, `work_m`, `diag_m`, `source_m`, `trans_m`, `urf_m`, `cqlp_m`, `solver_m`, `fr_m`/`freya_m`/`fr_input_m` (NBI) and others; the first line of each says what is in it. Routines use whole data modules, and take routines from other modules with `only`. Large arrays are allocatable, in `ainalloc` or the module allocators (`ownalloc`, `workalloc`, `eqalloc`, `urfalloc`, `tdtraloc`, `wpalloc`, ...). There is `implicit none` everywhere, but a local variable that is never set is still accepted: look for "may be used uninitialized" with `gfortran -O1 -Wall`. A local name that is also in a used module is a compiler error, but a name declared at the top of a module is silently hidden by a `use` inside a routine: declare constants in the routine.

**File prefixes:** `ain*` input, defaults and initialization; `cfp*` collision operator; `coef*` assembly of the FP coefficients; `diag*` density, energy and power diagnostics; `eq*` equilibrium and flux surfaces; `fr*`, `freya*`, `zfreya` NBI deposition (NFREYA, from ONETWO, with its own shared data in `fr_m`): `frnfreya` calls `freya` (birth points; `zfreya` is the path of one particle, `nbstop` the stopping) and `freyasou` (source on the mesh); `mic*` velocity/pitch-angle/poloidal meshes; `netcdf*` output; `pltfile` data for plots; `sou*` particle sources; `td*` radial dimension, with `tdtr*` transport, `tdsxr*` soft X-ray and `tdnpa*` neutral particle diagnostics; `urf*` RF from ray-tracing data; `vlf*`, `vlh*` simplified RF models; `rdc_multi` externally computed diffusion coefficients; `wp*` CQLP; `adc*` atomic data.

The `.f` files (`r8blas.f`, `r8lsode.f`, `zcunix.f`, `r8subs.f`, `znonsym.f`) are libraries by others, left in fixed form and outside of modules. `for_lsode` in `r8lsode.f` is called by nothing but must stay, because it initializes the ODE solver.

Dead code, backup copies and old makefiles were removed on 2026-12-27; `docs/dead_code.md` says what looks unused but must stay. The last commit that has them is f1039e2. Do not add new ones: git has the history. `python3 python/dev/dead_code.py` lists unreachable routines and unused shared variables.

## Conventions

- **Adding a namelist variable:** declare it and add it to a namelist in `input_m.f90`, set its default in `aindflt.f90` (`eqindflt.f90` for equilibrium, `urfindfl.f90` for RF), check it in `ainsetva.f90` if needed, and document it in `cqlinput_help`. NBI variables go in `fr_input_m.f90` and `frinitl.f90`. Run `python3 python/dev/check_help.py`: it must print "0 items"; exceptions are in its table `ACCEPT`.
- **Removing a namelist variable:** add its name to `tunused` or `told` in `error_m.f90` and to the same list in `python/update_cqlinput.py`, so that a run with an old file says so, and the converter takes it out. Do not add a variable that another one decides, or a switch that has only one value: 125 of these were removed on 2026-12-29 (c[439]). Mirror machines are in CQL3D-m only.
- `radcoord` only says what `rya` and `ryain` are. For a length use `rz`, `rrz` or `rzmax` (cm, from the toroidal flux for every `radcoord`, set once in `tdrz`), never `rya*radmin` or `rhomax`. Before `tdrz`, `radmin` is only the input, not the size of the plasma.
- `lrzmax > lrz` solves for `f` on some of the surfaces only (`lrindx`); `rya` and `scatfrac` act whenever they are given.
- `docs/cqlinput_help` is the reference for all inputs. It is about 260 kB, so search it rather than reading it whole. Switches are mostly `character*8` strings, `"enabled"`/`"disabled"`.
- **Change log:** code changes are recorded at the top of `docs/a_change.h` as numbered `c[NNN]` entries, under the version string that is also set in `param_m.f90` (`cql3d_turbo_YYMMDD.n`). Changes in the code are marked with initials and date, e.g. `!YuP[2024-02-27]`. A change that alters results or needs other input also goes in `docs/changes_since_251215.md`, which is for users.
- Style: lower case, two blanks for each level, lines up to 100 characters, `real(dp)`, `==` and `/=`, `!` comments. `trans.h`, `advnce.h` and `wpadvnc.h` hold statement functions and are included after the declarations.
- Do not leave old code in comments.
- Units are cgs, with energies in keV and electric field in V/cm, unless `cqlinput_help` says otherwise.
- `docs/rdc_binary_format.md` describes the binary form of `rdcfile` (RF coefficients from TORIC or AORSA). A change of the format in `rdc_multi` must also be made there and in `python/rdc_text2bin.py`, with a new number in `CQLRDC01`.
- What is still open, and decisions that stand: `docs/handoff.md`. Remove what is done from it.
- Background on the physics: `archived_docs/README_cql3d_overview`, and the CQL3D manual, `docs/cql3d_manual.pdf`, or http://www.compxco.com/cql3d.html.
