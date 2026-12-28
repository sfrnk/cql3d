# Dead code: what was removed

Done on 2026-12-27, c[382]-c[385]. **The last commit that has everything below is 599bf14**; `git show 599bf14:FILE` prints a removed file. The source went from 646 to 449 tracked files and lost about 72,000 lines. Serial results are bitwise identical before and after.

| Commit | Removed | Lines |
|---|---|---|
| a9a0150 | Makefiles and batch scripts for other machines, `make_archive/`, both OSX makefiles | 21,986 |
| c9b2dc2 | Dated and backup copies, `impavnc.f`, `dskin*.f`, `mpilib.f`, unused files in `mpi/` | 32,630 |
| a9f3501 | 117 routines that nothing called | 9,240 |
| 62452d7 | Branches that could never run: `ialpha`, `eseswtch` with `esefld.f` | 429 |
| 8a258da | Text restart (`tdwritef.f`, parts of `tdreadf.f`), fixes for old namelists (`ainadjnl*`) | 585 |
| 5d5cdb6 | About 130 unused names in `comm.h`, `frcomm.h`, `name_decl.h`, `frname_decl.h` | 139 |
| 740eb1a | Commented-out code in 221 files | 7,328 |

## What users will notice

| Input | Now |
|---|---|
| `nlrestrt="enabled"` | stops; use `"ncdfdist"` or `"ncregrid"` |
| `nlrestrt` with `cqlpmod="enabled"` | stops. CQLP has no restart: the .nc restart fills only the first point along the field line |
| `nlwritf="enabled"` | warning, acts as `"ncdfdist"`; no text file `distrfunc` |
| `eseswtch="enabled"` | stops; cql3d-m has a better version |
| two `&setup` sections, or `&fsetup` | stops with a hint to rename the first one to `&setup0` |

## Kept on purpose
- **`for_lsode` in `r8lsode.f`.** Nothing calls it, but it is a `BLOCK DATA` unit that sets the starting values of the ODE solver. Without it the build would still link, and `lsode` would start from undefined counters.
- Everything behind Ampere-Faraday, `itsol`/`it3dv`/`it3drv`, CQLP, `vlf`, `vlh`, `rdcmod`, tested or not, and operator splitting (`implct="disabled"`, `exsweep*.f`).
- Routines that are reachable but not run by any case (`coverage.md`). Not being tested does not make them dead.
- Unused variables that are in a namelist, so that old input files can still be read.
- Notes in comments: explanations, formulas, dated remarks with a reason, and code marked `BUG?` in `freya.f` and `zfreya.f`.

## Still open

| Item | Question |
|---|---|
| `soln_method="itsol1"` | The help calls it a cross-check only. It runs with `precond="lu"`, where it is the same as `itsol`, and stops with `ilut` |
| `implct="disabled"` | Its current differed by 58% from the implicit solver in a trial run on test 2 |
| `achief1.f` for `lrzmax=1` | Duplicates `tdinitl` initialization, and no test runs it. It had missed two calls, so that no such run started before c[391]. Fold it into `tdinitl`? |
| `noplots="enabled1"` and PGPLOT | Keep in-code plotting, or move plots to a script reading the .nc file? |
| Namelist variables that are read but not used | `check_help.py` lists them. Removing them breaks old input files |
| Restart for CQLP | `tdreadf.f` would have to read all `ls` points; the .nc file has them |

## Checking again

`python3 audit/dead_code.py` should report 0 unreachable routines. It also lists variables of the data modules that nothing uses; there should be none. Its count of commented-out lines (about 850) is what is left of formulas and notes that look like code. For another round: one group per commit, and require bitwise identical serial output with `compare_nc.py --ignore version`.
