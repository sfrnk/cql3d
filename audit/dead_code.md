# Dead-code inventory

Nothing has been deleted. Sources: `dead_code.py` (text scan), the linker (`--gc-sections` on the serial build), gcov (`coverage.md`), and constant switches found by reading.

| Group | Lines | Verdict |
|---|---|---|
| 118 routines nothing calls | about 8,140 | safe to delete |
| Commented-out code | about 5,800 | safe to delete, except notes that explain physics |
| Dated and backup copies of source files | 24,928 | safe to delete, git has the history from 2018 on |
| Files no makefile compiles | 1,892 | `impavnc.f` safe; `dskin*.f` your decision |
| Branches that can never run | about 150 | safe to delete |
| 120 files in `make_archive/`, 24 top-level makefiles | | your decision |

The linker independently dropped 116 of the 118 routines. The other two are `mpiwtime` (MPI only) and `hpalloc0` (an empty stub), and neither has a caller.

## Safe to delete

**Routines** (`python3 audit/dead_code.py` prints the full list with line numbers)

| File | Routines | Lines | What it is |
|---|---|---|---|
| `zfreya.f` | 49 | 2,971 | HEXNB excited-state beam stopping and old ONETWO helpers |
| `frsubs.f` | 17 | 1,844 | IMSL-style eigenvalue, spline and linear solvers for HEXNB |
| `adcaut.f`, `adcdo.f`, `adcout.f` | 12 | 625 | autoionization part of ADPAK, printing |
| `it3dalloc.f` | 1 | 550 | `de_alloc`, call commented out in `a_cqlp.f:282` |
| `urfb0.f` | 1 | 492 | `urfb_add` |
| `zcunix.f` | 8 | 242 | file helpers, `erf` |
| others | 30 | about 1,400 | among them `frnbdep2`, `prpprctr`, `pltfofvv`, `psifppy`, `wpcthta`, `block` in `zblock.f` |

**Do not delete `for_lsode` in `r8lsode.f`.** It is a `BLOCK DATA` unit that nothing calls, but it sets the starting values of the ODE solver. Without it the build would still link and `lsode` would start from undefined counters. `d01bbf_data` and `hexnb_data` in `zfreya.f` only serve the dead HEXNB code and can go with it.

**Branches that can never run**
- `cfpcoefn.f:735-816` and `cfpcoefr.f:426-493`: `ialpha` is set to 2 at the top.
- `eseswtch` code (`esefld.f`, `tdchief.f:358`): the input checks make it unreachable (`formulation.md`, S2). Delete or repair.

**Old markers.** About 300 `c%OS` lines, 42 Cray directives (`cdir$`), 24 `CPTR` preprocessor marks, and most of the 970 `cBH` lines that hold code rather than text.

**Unused names in the shared headers:** 13 in `comm.h`, 9 in `name_decl.h`, 97 in `frcomm.h`, 3 in `frname_decl.h`. Removing a name from a namelist breaks old input files, so do `name_decl.h` last.

**Files:** `impavnc.f` (replaced by `impavnc0.f`), `original__comm.h`, and every `*.f_*`, `*.h_*`, `*.bak` copy.

## Your decision

| Item | Question |
|---|---|
| `dskin.f`, `dskin_idl.f`, `dskin_main.f` | Stand-alone reader for the old text distribution file. Does anyone use it? |
| `make_archive/` and makefiles for retired machines (Edison, Franklin, Hopper, ...) | Which machines still matter? |
| Text restart (`tdreadf.f` 356 lines, `tdwritef.f`), next to the netCDF restart | Drop it? |
| `implct="disabled"` (`exsweep*.f`) | Keep the operator-splitting solver? It gave a very different current in the smoke run |
| `soln_method="itsol1"` | The help calls it a cross-check only, and it stops in the smoke run |
| `ainadjnl` (`aindfpa.f:72,206`) | Converts namelists from before `setup0` existed. Still needed? |
| `achief1.f` for `lrzmax=1` | Duplicates `tdinitl` initialization, and no test runs it. Fold it into `tdinitl`? |
| `noplots="enabled1"` and PGPLOT | Keep in-code plotting, or move plots to a script reading the .nc file? |

## Keep
- Everything behind Ampere-Faraday, `itsol`/`it3dv`/`it3drv`, CQLP, `vlf`, `vlh`, `rdcmod`, tested or not.
- The 142 routines that are reachable but not run by any case (`coverage.md`). Not being tested does not make them dead.

## How to delete safely
One group per commit. After each, build all three executables and require serial output bitwise identical to the previous commit for all tests with `compare_nc.py`.
