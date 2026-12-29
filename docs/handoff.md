# Handoff: what is left to do

State of 2026-12-29: version `cql3d_turbo_261229.2`, up to c[446], all on `master`. Finished, with nothing half done: the errors in the physics, speed, memory, the conversion to Fortran 90, the iterative solver `it3drv`, the plots, the error handling, the tidy-up (directories, one Makefile, namelists, tools for the terminal, the name CQL3D Turbo), and the beams. Tags mark the last version of the original authors (`compx-251215.2`) and the last one in fixed form (`pre-f90`).

**Checked on this version, 2026-12-29:** regression tests, serial and MPI (2 ranks x 4 threads): PASSED, with new references for tests 5 and 5i. `freya_test.py`, `diffusion_test.py`, `error_test.py` and `terminal_test.py`: PASSED. **`tolerance_test.py`: FAILED in one of 7 rows, see 21 below.** All 42 trial runs end normally, and those without a beam give the same `.nc` files as before c[443], bit by bit, except for the copy of the input (`plt_input`). With `LTO=1` on the Intel laptop (gfortran 11) test 5 misses its limit, also before c[443]: see 3 below. Not repeated on the AMD desktop since c[443]. `shared_writes.py` and `error_sites.py`: 0 items. Not run: reading of NIMROD data, `eqsource="topeol"` and `"tsc"`, `wptrafx` (CQLP), the Intel and Perlmutter builds, and the batch scripts for Perlmutter.

What changed for users is in [changes_since_251215.md](changes_since_251215.md).

## For you, in the order I recommend

| # | What | Details |
|---|---|---|
| 1 | **Decide which earlier runs to repeat.** First those with knock-on electrons, `pltprpp="enabled"` and several surfaces: their source was wrong by factors of 2 to 3. Then radial transport and pinch, Ampere-Faraday, neutral beams, and the old iterative solvers | [changes_since_251215.md](changes_since_251215.md) |
| 2 | **Decisions about the physics:** D7 (bounce time), D8 (`fbcur`), D29 and D35 (bootstrap current), D34 (losses) | [formulation.md](formulation.md) |
| 3 | **Time link-time optimization on the Intel laptop.** On AMD it is on by itself (`LTO=1`), and gains 2% in ITER with 1 step and 5-8% in test 3 with 10 steps. Compare `make -j8 cql3d` with `make -j8 cql3d LTO=1` on the laptop; if it is faster there too, make it the default in `make/mpi.mk`. With gfortran 11 on the laptop, `LTO=1` misses the limit of one variable in test 5: `powers_int` 2.0e-6, limit 1.6e-6, with c[442] and with c[446]; probably roundoff. Most of the gain is in `impavnc0`, where small routines of other files are inlined (probably `bsl` and `bsu`); moving these into the file might give the same to all builds | [performance.md](performance.md), section "AMD processor" |
| 4 | **Perlmutter:** build, run the regression tests, find the best layout with `layout_scan.py`, and change the batch scripts. They start 128 ranks x 1 thread, but only as many ranks as there are surfaces get work | builds `perlmutter-gnu` and `perlmutter-intel` not tried since the conversion. The CPUs there are also Zen 3 from AMD, so try `-flto` with `perlmutter-gnu` |
| 5 | **Binary RF files:** change the writers in TORIC and AORSA | [rdc_binary_format.md](rdc_binary_format.md) |
| 6 | **Convert your input files** with `python/update_cqlinput.py`. Inputs made with `cql3dui` of CompX need it too, and converted ones do not work in CQL3D-m or the original code | [changes_since_251215.md](changes_since_251215.md) |
| 7 | **Build for OSX:** there is none at present, one is wanted later: a file `make/osx.mk`, like `make/mpi.mk`. It needs only a Fortran compiler, netCDF-Fortran, OpenBLAS and MPI now, no PGPLOT or X11 | |
| 22 | **Remove ADAS from the git history**, if you want: the files are still in every clone and on GitHub | section "ADAS in the git history" below |

## For anyone

| # | What | Details |
|---|---|---|
| 8 | **Tests with a pass criterion** for the ITER case, collisions and power balance (1, 8 and 13). The first is ready to run. Knock-on electrons, Ampere-Faraday, CQLP, `vlh`, `vlf`, `relativ="fully"` and restart are in no test with a reference | [coverage.md](coverage.md) |
| 9 | **`lossmode="frm_file"`** (S4) stops with an error, since it has never worked. Read the sizes from the file first, or remove the option | [formulation.md](formulation.md) |
| 10 | **Options that do not work:** `vlfmod` for electron cyclotron waves, `ngauss=9`, `jhirsh=0` with a surface on the axis | [coverage.md](coverage.md) |
| 11 | **`adimeth="enabled"`** gives negative densities in test 3 with D=1 m2/s and steps of 5 ms, with and without a pinch, also before c[421]. It runs with D=0.01 m2/s. Not studied | |
| 12 | **CQLP:** find out why it is so sensitive to rounding. Until then its trial run cannot be a reference. It has no restart either | [formulation.md](formulation.md) |
| 13 | **`chang="noneg"`** depends on the sign of `f`, however small it is, so with strong RF it needs `gmres_tol=1.d-7` (the default then) and about twice the iterations. If it ignored very small values, 1.d-3 might be enough, but results would change, also with `direct` | c[422], `coefwti.f90` |
| 14 | **One flux surface** (`lrzmax=1`): the code uses the radius `rovera(1)`, but `rya` in the `.nc` file has the value of the input variable `rya`, which is not used. Correcting it changes the file | `ainsetva.f90`, `netcdfrw2.f90` |
| 15 | **Intel:** build with `BUILD=intel` and run the regression tests | not tried since the conversion |
| 16 | **Speed:** nothing large that is simple is left. Runs with many steps could keep the LU, and machines with more than about 10 cores would gain from threads in the parts that now use one. | [performance.md](performance.md) |
| 17 | **`xl` in the .nc file is shifted by one point** relative to `fl`: `netcdfrw2` writes `xlm` from index 0, `fl` starts at 1. `plot_cql3d.py` corrects it. Other scripts that plot `fl` against `xl` are wrong by one mesh point. Correcting it changes the file, so also the reference results | `netcdfrw2.f90`, search `'xl'` |
| 18 | **Plots of X-ray spectra and fusion power at steps `nplt3d`:** the file has them for the first and last step only. The `.ps` file had them | [plot_data.md](plot_data.md) |
| 19 | **Wrong warning from `equilib`:** "the eqdsk file has the largest psi on the magnetic axis: sign of psi reversed" is printed for every eqdsk file. The second of the two calls is only the change to the convention of the code, and should not warn | `equilib.f90`, after `epsi(i,j)=-epsi(i,j)*1.e8` |
| 20 | **Eqdsk files with `F=R*B_phi` and `btor` of different sign** stop with an error about psi=NaN, since `eqrhopsi` takes the root of a negative flux. The ITER file of TORIC is one. A clear message, or the sign of `btor` for `F`, would help | `equilib.f90` |
| 21 | **`it3drv` with `chang="noneg"`:** in test 5 with diffusion the energy of one surface is 1.2% wrong with the default `gmres_tol=1.d-7`, and 6e-10 with 1.d-9. This is not new: before c[443] it was wrong for 5 of 7 values of `ranseed` (once by 27%), and `tolerance_test.py` passed only since the default one was lucky. Perhaps the default should be 1.d-9; time not measured | `it3dlu.f90` |

## Needed from B. Harvey and Yu. Petrov
Also noted in `vlf.f90`, `sourceko.f90`, `ampfar.f90` and `README_cql3d_tests`.
- `g128742.00335`, the equilibrium for `cqlinput_nstx_freya`. Another NSTX equilibrium is used in its place.
- A working electron-cyclotron input for `vlfmod`, and trusted runs with knock-on electrons, Ampere-Faraday or pellets.
- Answers on D18, D27, D28 and D33 in `formulation.md`.

## ADAS in the git history
`adas_dir` is gone from the present version, but it is in all commits since 2018. `git filter-repo` takes it out. Tried on copies on 2026-12-29: all 129 commits and both tags stay, and apart from `adas_dir` each has the same files as before. Nothing was done to this repository or on GitHub.

**It gives every commit another hash,** and needs a forced push. Before it: push everything, and tell everybody who has a clone.

```bash
pip install git-filter-repo
URL=git@github.com:sfrnk/cql3d_turbo.git
git clone --mirror $URL turbo_backup.git        # keep this one until all is well, but private
git clone --mirror $URL turbo_clean.git
cd turbo_clean.git
git filter-repo --invert-paths --path adas_dir
git log --all --oneline -- adas_dir             # must print nothing
git log --oneline | wc -l                       # the same number as in turbo_backup.git
git push --force --mirror $URL                  # this replaces the history on GitHub
```

Then, in each folder with a clone, with nothing uncommitted (`git status`), since this drops local commits:

```bash
git fetch origin --tags --force && git checkout master && git reset --hard origin/master
git branch -D freya                             # and other old branches
git reflog expire --expire=now --all && git gc --prune=now
```

- **Nobody may merge or push an old clone afterwards:** that would bring the files back. A new clone is the safest; `sample_data`, `exec` and `obj` are not in git and have to be moved by hand.
- GitHub still shows old commits to anyone who knows their hash, until its support removes them ("remove cached views"). Forks keep the files too.
- Hashes in the documents have to be changed, except in links to other repositories:

| Old | New | Quoted in |
|---|---|---|
| 599bf14 | f1039e2 | `CLAUDE.md`, `a_change.h`, `dead_code.md` |
| 954e5d1 | d42e291 | `performance.md` |
| caf3c81 | 0657d55 | `performance.md` |
| a1ea4e9 | b480aa2 | `README_cql3d_tests` |
| bca8501 | a76f640 | `docs/README.md` |
| e2efc6b | c0932bb | `dead_code.md` |
| ffb47e7 | 7829b79 | `dead_code.md` |

These new hashes were the same in two trials, and do not depend on later commits. A list of all of them is in `filter-repo/commit-map` in `turbo_clean.git`.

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
- `CLAUDE.md` has the build, the checks, and the rules for MPI and threads.
- **Make a baseline first:** build the present commit and keep the output of `trial_runs.py`. No such output is stored.
- **Not in git:** the ITER input, `sample_data/iter_sn2` (6.6 GB, in `.gitignore`; it can be made from TORIC's `sample_data/toric_iter_maxwellian`: the files `du0u0_input_1` and `_2`, and `ips-eqdsk.geq` as `eqdsk` with the sign of `F` changed to positive. `run_cases.py` then uses `examples/iter/cqlinput`), and the equilibrium that stands in for `g128742.00335`, `~/codes/plasma_state/geq2ps/g104403.nstx`. Without them the trial runs `iters` and `beam` fail.
