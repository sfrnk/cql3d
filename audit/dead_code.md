# Unused code

`python3 audit/dead_code.py` finds nothing left that could be deleted safely: all routines of the code can be reached, and all variables of the data modules are used. The two routines it lists, `dlamc3` and `iparmq`, are in the library file `r8blas.f`. Its count of commented-out lines, about 850, is formulas and notes that look like code.

What was removed in December 2026 is in c[382]-c[385] of `a_change.h`. The last commit that has it is 599bf14; `git show 599bf14:FILE` prints a removed file.

## Must stay, although it looks unused
- **`for_lsode` in `r8lsode.f`.** Nothing calls it, but it is a `BLOCK DATA` unit that sets the starting values of the ODE solver. Without it the build would still link, and `lsode` would start from undefined counters.
- Everything behind Ampere-Faraday, `itsol`/`it3dv`/`it3drv`, CQLP, `vlf`, `vlh`, `rdcmod`, tested or not, and operator splitting (`implct="disabled"`, `exsweep*.f90`).
- Routines that are reachable but not run by any case (`coverage.md`). Not being tested does not make them dead.
- Unused variables that are in a namelist, so that old input files can still be read.
- Notes in comments: explanations, formulas, dated remarks with a reason, and code marked `BUG?` in `freya.f90` and `zfreya.f90`.

## Your decision

| Item | Question |
|---|---|
| `soln_method="itsol1"` | The help calls it a cross-check only. It runs with `precond="lu"`, where it is the same as `itsol`, and stops with `ilut`. Remove? |
| `achief1.f90` for `lrzmax=1` | Duplicates the initialization in `tdinitl`, and no test runs it. Fold it into `tdinitl`? |
| `noplots="enabled1"` and PGPLOT | Keep plotting in the code, or move plots to a script reading the .nc file? |
| 71 namelist variables that are read but not used | `check_help.py` lists them. Removing them breaks old input files |
| Restart for CQLP | There is none. `tdreadf.f90` would have to read all `ls` points; the .nc file has them |

For another round: one group per commit, and require bitwise identical serial output with `compare_nc.py --ignore version`.
