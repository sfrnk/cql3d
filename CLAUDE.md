# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

CQL3D is a bounce-averaged, multi-species, collisional/RF-quasilinear Fokker-Planck code for toroidal plasmas (2D in momentum, 1D in generalized radius). It is mostly fixed-form Fortran 77 with some f90 features (pointers, `allocate`), in a flat directory with one main subroutine per file.

## Build

Requires netCDF-Fortran, PGPLOT and X11. `PGPLOT_DIR` must point to the directory containing `libpgplot`.

```bash
# MPI, gfortran + OpenMPI -> xcql3d_mpi.wsl_gfortran
make -j8 -f makefile_mpi.wsl_gfortran

# MPI, Intel ifx + Intel MPI -> xcql3d_mpi.wsl_intel (use a separate shell from the OpenMPI build)
source /opt/intel/oneapi/setvars.sh && make -j8 -f makefile_mpi.wsl_intel

# Serial, gfortran -> xcql3d_gfortran64
make -j8 -f makefile_gfortran64.Ubuntu
```

- Each makefile only sets compiler and flags, and includes `makefile_common`, which has the source list, the rules and the options. A new `.f` file goes in `SOURCES` there, once. `makefile_mpi_gnu.perl` and `makefile_mpi_intel.perl` are for Perlmutter (NERSC), with batch scripts in `perlmutter/`. There is no OSX makefile at present.
- Options on the command line: `DEBUG=1` (bounds checks, separate objects and an executable ending in `_debug`), `BLAS=openblas|system|reference`, `SPARSELU=umfpack|none`. Run `clean` when changing BLAS or SPARSELU. The serial makefile defaults to `reference` and `none`, which gives the reference results; the WSL ones use OpenBLAS, and UMFPACK if installed.
- Objects go in `obj_*` directories, one per build. Unresolved symbols fail the link.
- Reals must be promoted to 8 bytes (`-fdefault-real-8`, or `-real-size 64` for ifx). Arguments to PGPLOT routines must therefore be explicitly `REAL*4`, including literal constants.
- Keep `zfreya.f` at `-O1` (higher optimization has broken its `adas_dir` file names), and keep `-fp-model precise -heap-arrays` for ifx (without them at `-O3`, currents in regression test 5 were wrong by 10-20%).

## Run and test

The executable takes no arguments. It reads the namelist file `cqlinput` and any files it names (eqdsk, ray data) from the current directory, and writes `<mnemonic>.nc` and `<mnemonic>.ps` there. MPI executables run with any number of ranks, also one. Cross-section data is looked up relative to the run directory (`./adas_dir/`, falling back to `/usr/local/adas_dir/`; `./ADPAK_data/`), so link these in when a case needs them.

**What to verify:** build and test only the gfortran MPI makefile (`makefile_mpi.wsl_gfortran`), and compare it with the result of the serial gfortran build. Do not build or test the Intel and Perlmutter makefiles unless asked: checking every compiler has cost a lot of time.

The cases are in `00_Cql3d_Regression_Tests/`, described in `README_cql3d_tests`. Run and check them with:

```bash
python3 audit/run_cases.py --exe ./xcql3d_mpi.wsl_gfortran --np 4 --out DIR    # serial without --np; --cases 1.0,2,6 for some
python3 00_Cql3d_Regression_Tests/check_results.py DIR                         # PASSED or FAILED against the references
python3 audit/compare_nc.py A.nc B.nc --ignore version                         # two outputs, exact
```

- Each case takes seconds. The ray data for test 4 comes from `test_results_201026.zip`; test 7 is three runs in sequence. Cases 7i, 3i and 5i are tests 7, 3 and 5 with an iterative solver. `tests.sh` has the steps by hand.
- No regression test covers Ampere-Faraday, CQLP, `vlh`/`vlf`, the fully relativistic operator, knock-on electrons or restart. `audit/trial_runs.py` runs these too, several at once, and compares with the output of an earlier run (`--against DIR`). It shows changes, not whether results are right; see `audit/coverage.md`.
- A completed run prints `>>> END OF CQL3D PROGRAM <<<`. The present references are `test_results_261227.zip`. A change that should not affect results must give bitwise identical serial `.nc` files; serial and MPI agree to roundoff.

## MPI is inserted by a preprocessor

There is one source for serial and MPI. In MPI builds, `mpi/doparallel.py` processes every `.f` file before compilation:

- Comment lines such as `CMPIINSERT_BCAST_DISTRIBUTION` are replaced by the block with that name in `mpi/mpins_par.f`. A key with no matching block (e.g. a misspelled one) is silently left as a comment. In the serial build these are all plain comments.
- Any statement containing lowercase `write(*,`, `print*` or `write(6,` (`mpi/patterns.mpi`) is commented out. The match is case-sensitive: output that must appear in MPI runs is written in uppercase (`WRITE(*,*)`, `PRINT *,`), usually inside `CMPIINSERT_IF_RANK_EQ_0` ... `CMPIINSERT_ENDIF_RANK`.
- Compiler errors from MPI builds refer to `obj_wsl_*/<name>_mpitmp.f`. Fix the original `.f`, not that file.

Work is distributed over flux surfaces, and over rays for the QL coefficients. Each surface belongs to one rank (`ownsurf.f`): `iowner(ll)`, and a contiguous block `l1own:l2own` per rank. Rank 0 owns all surfaces for CQLP, and for `it3dv`/`it3drv` with `precond="ilut"`.

- The owner alone computes the coefficients, solves for `f` and does the power diagnostics. Only it has `cal`...`cfl`, `eal`, `ebl`, `scal`, `di`, `dj`, `fxsp`, `source`, `ss`, `ssy`, `ssyy`, `tot` and `rdcb`...`rdcf` for that surface: they are allocated for `l1own:l2own` only (`ownalloc`). Test `lown_`, set by `tdnflxs`, before using them.
- `f` and the small arrays are complete on all ranks after `own_gthr` and `own_diag` in `tdchief`. New state computed by the owner has to be added there. For plots and flux output rank 0 borrows coefficients with `own_swap`.
- Arrays of an option that is off have one surface or none (`lgone(l)`, `lspas_`). A build with `-fsanitize=address` finds uses of data that a rank does not have.

## Architecture

**Control flow.** `a_cqlp.f` (main) -> `abchief` -> `tdchief`, which holds the whole run: read `setup0`, initialize, then the time-step loop (label 10 to `go to 10`). Each step does NBI (`frnfreya`), RF (`urfchief`), the velocity-space solve for each surface (`achiefn`), optional electric field iteration (`eflditer`) or Ampere-Faraday iteration (`ampf*`), radial transport (`tdtransp`), then diagnostics, plots and netCDF output.

- `tdinitl` does the initialization for normal runs. `lrzmax=1` runs instead go through `achief1`, which repeats much of the same initialization sequence, so changes to initialization may be needed in both.
- `achiefn(kopt)` advances one surface: sources (`sourcee`), collisional coefficients (`cfpcoefc`, which calls `cfpcoefn`, or `cfpcoefr` for the fully relativistic operator), then `impavnc0`, which builds and solves the implicit matrix (`exsweep` is the operator-splitting alternative, `implct="disabled"`). `kopt=1` is diagnostics only; `kopt=3` is for the Ampere-Faraday iteration.
- `soln_method` selects the solver in `impavnc0`: `direct` (LU per surface, `lu_method` UMFPACK or LAPACK), or GMRES with `itsol` (per surface), `it3dv` (all surfaces at once), or `it3drv` (all surfaces including radial transport, with terms from `tdtranspn`; one general species). For GMRES, `precond="lu"` (default with UMFPACK) uses `it3dlu.f`, which `tdchief` calls after the loop over surfaces; `precond="ilut"` is SPARSKIT in `impavnc0` and needs `gmres_tol=1.d-10` for correct currents. Except with `it3drv`, transport is done by splitting in `tdtransp`.

**CQL3D and CQLP modes share the code.** With `cqlpmod="enabled"` the code solves along the magnetic field line on one flux surface, without bounce averaging. The same arrays are used, but the spatial index runs over distance along the field instead of radius, and `lrors` is `ls` instead of `lrz`. Check which mode a routine is used in before changing how it uses `l_`.

**Current-surface state is global.** `tdnflxs(ll)` sets `l_` (index of the surface being solved), `lr_` (its index on the full radial mesh), `lmdpln_`, and per-surface values such as `itl`, `itu`, `iyh`, `n`. Most routines use these implicitly, so call `tdnflxs` in any new loop over surfaces. The distribution function is `f(i,j,k,l_)`: pitch angle, momentum, general species, surface.

**Shared data.** Nearly all routines use `implicit integer (i-n), real*8 (a-h,o-z)` and include `param.h` (size limits, version) then `comm.h` (all common blocks, which includes `name_decl.h`). A misspelled variable is therefore silently a new local variable, and declaring a local name that is also in common shifts the common block. After moving code to a new routine, compile it with `gfortran -O1 -Wall` and look for "may be used uninitialized". Large arrays are pointers in common, allocated in `ainalloc` or the module allocators (`ownalloc`, `eqalloc`, `urfalloc`, `tdtraloc`, `it3dalloc`, `wpalloc`, ...).

**File prefixes:** `ain*` input, defaults and initialization; `cfp*` collision operator; `coef*` assembly of the FP coefficients; `diag*` density, energy and power diagnostics; `eq*` equilibrium and flux surfaces; `fr*`, `freya*`, `zfreya` NBI deposition (NFREYA, from ONETWO, with its own common blocks in `frcomm.h`); `mic*` velocity/pitch-angle/poloidal meshes; `netcdf*` output; `plt*` plots; `sou*` particle sources; `td*` radial dimension, with `tdtr*` transport, `tdsxr*` soft X-ray and `tdnpa*` neutral particle diagnostics; `urf*` RF from ray-tracing data; `vlf*`, `vlh*` simplified RF models; `rdc_multi` externally computed diffusion coefficients; `wp*` CQLP; `adc*` atomic data.

Dead code, backup copies and old makefiles were removed on 2026-12-27 (`audit/dead_code.md`); the last commit that has them is 599bf14. Do not add new ones: git has the history. `for_lsode` in `r8lsode.f` is called by nothing but must stay, because it initializes the ODE solver. `python3 audit/dead_code.py` lists unreachable routines and unused shared variables.

## Conventions

- **Adding a namelist variable:** declare it and put it in a common block in `name_decl.h`, add it to a group in `name.h`, set its default in `aindflt.f` (`eqindflt.f` for equilibrium, `urfindfl.f` for RF), check it in `ainsetva.f` if needed, and document it in `cqlinput_help`. NBI variables go in `frname.h`, `frname_decl.h` and `frinitl.f`.
- `cqlinput_help` is the reference for all inputs. It is about 260 kB, so search it rather than reading it whole. Switches are mostly `character*8` strings, `"enabled"`/`"disabled"`.
- **Change log:** code changes are recorded at the top of `a_change.h` as numbered `c[NNN]` entries, under the version string that is also set in `param.h`. Changes in the code are marked with initials and date, e.g. `!YuP[2024-02-27]`.
- Code must fit in columns 7-72. A `!` in column 6 is a continuation mark, not a comment, and some files use it (`wparsou.f`, `wpcheck.f`, `tdoutput.f`, ...).
- Do not leave old code in comments.
- Units are cgs, with energies in keV and electric field in V/cm, unless `cqlinput_help` says otherwise.
- Background on the physics: `README_cql3d_overview`, and the CQL3D manual, `doc/cql3d_manual.pdf` if present (`doc/` is not tracked in git; the tracked `cql3d_manual` symlink points to the original developer's machine), or http://www.compxco.com/cql3d.html.
