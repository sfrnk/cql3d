# Unused code

`python3 python/dev/dead_code.py` finds nothing left that could be deleted safely: all routines of the code can be reached, and all variables of the data modules are used. The three routines it lists, `ddot`, `dlamc3` and `iparmq`, are in the library file `r8blas.f`. Its count of commented-out lines, about 800, is formulas and notes that look like code.

What was removed in December 2026 is in c[382]-c[385], c[424], c[425], c[428], c[438] and c[439] of `a_change.h`. `git show f1039e2:FILE` prints a file removed in c[382]-c[385], and `git show c0932bb:FILE` one removed later (plots, `achief1`). For files removed in c[438] and c[439] (old Python scripts, `urfrays`): `git show 7829b79^:FILE`, where all were in the main directory. The RF routines replaced in c[461] (`urfb0`, `urfdamp1`, `urfdamp2`, `urffflx`, `urfmidv`, `urfpack`, `urfpackm`): `git show 9372896:src/FILE`.

## Must stay, although it looks unused
- **`for_lsode` in `r8lsode.f`.** Nothing calls it, but it is a `BLOCK DATA` unit that sets the starting values of the ODE solver. Without it the build would still link, and `lsode` would start from undefined counters.
- Everything behind Ampere-Faraday, `itsol`/`it3dv`/`it3drv`, CQLP, `vlf`, `vlh`, `rdcmod`, tested or not, and operator splitting (`implct="disabled"`, `exsweep*.f90`).
- Routines that are reachable but not run by any case (`coverage.md`). Not being tested does not make them dead.
- Notes in comments: explanations, formulas, dated remarks with a reason, and code marked `BUG?` in `losstor.f90` and `netcdfrw2.f90`.

## Your decision

| Item | Question |
|---|---|
| Restart for CQLP | There is none. `tdreadf.f90` would have to read all `ls` points; the .nc file has them |

For another round: one group per commit, and require bitwise identical serial output with `compare_nc.py --ignore version`.
