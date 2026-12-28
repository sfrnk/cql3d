# Test coverage audit

## Now (2026-12-28, Fortran 90 version)

All cases of `trial_runs.py` with the serial version run 26,806 of 41,314 executable lines (65%). They do not enter 154 of 580 routines; 133 of these (5,729 lines) are in the code itself, the others in libraries. The serial build has no sparse solver and no MPI, so `it3dlu.f90`, `lusp.f90` and some small routines count as not run here although the MPI runs use them. Without these, the largest are:

| Files | Lines | What |
|---|---|---|
| `adc*` | 874 | atomic data |
| `ainpla.f90` | 612 | pellet and impurity ionization states |
| `netcdfrw2.f90` | 528 | `f3dwrite`, `f4dwrite`, `ncwritef4d` |
| `pltrun.f90`, `pltfluxs.f90`, `pltelec.f90`, `pltlosc.f90` | 497 | plots |
| `eqelpse.f90`, `eqtopeol.f90` | 398 | Miller and other analytic equilibria |
| `zfreya.f90`, `freya.f90`, `frsubs.f90` | 413 | beam orbit losses, reading of NUBEAM data |
| `netcdfrf.f90`, `urfwrite*.f90`, `urfwr0*.f90` | 277 | output of RF data |
| `wptrafx.f90`, `wpchgdy.f90` | 164 | CQLP with transport |
| `tdinlegw.f90`, `tdtscinp.f90` | 290 | Legendre weights, input for TSC |
| `dskout.f90`: `read_data_files` | 131 | NIMROD data |
| `cfpcoefn.f90`: `cfp_integrals_*` | 129 | tables of collision integrals |
| `baviorbt.f90`, `lossegy.f90`, `lossorbm.f90` | 205 | orbit shift and loss models |
| `achief1.f90` | 106 | `lrzmax=1` |

New trial runs since the audit: `efit` (iteration for a target current) and `pinch` (iteration for the pinch velocity). `python3 audit/coverage.py` has the full list. The rest of this file is the audit from before the conversion.

## Audit, 2026-12-27

Measured with gcov on the serial code (`-O0`), one coverage directory per case, merged with `audit/coverage.py`. Counts are executable lines, 47,021 in 636 routines.

| Cases | Lines run | Routines never entered |
|---|---|---|
| Regression tests 1.0, 1.1, 2, 3, 5, 6, 7 | 20,847 (44%) | 340 |
| + test 4, beam, ITER, and 12 smoke runs of untested options | 27,228 (58%) | 258 |

Of the 258 routines, 116 cannot be reached at all (see `dead_code.md`) and 142 (6,792 lines) can. A line that ran is not a line that was checked: no case had an automatic pass criterion then. Now `check_results.py` checks the regression tests and 7i, 3i, 5i, and `trial_runs.py` compares runs of most options below with an earlier version.

The MPI blocks are not in these numbers. gcov was run on the serial build only.

## What the regression tests really exercise
- **Test 1.1 adds one line** over the other tests, and test 6 adds two over the runnable ones. They check physics values, not other code paths.
- **Test 4** is the only one with `eqsym="none"`. It needs a `genray.nc` that is not in the repo. `run_cases.py` rebuilds one from the archived `MAST_test.0_krf001.nc`.
- **Knock-on electrons are never tested.** Tests 1 and 6 set `knockon='enabled'` with `nonko=10000`. Test 3 sets `nonko=0`, but it also has `nso=0`, and `sourcee.f:40` then returns before `sourceko` is called. Nothing warns the user.
- **`relativ="fully"`** (`cfpcoefr.f`, 558 lines) is in no test.

## Smoke runs of untested options
Each is a regression input plus the settings shown, run once. "Runs" means it reached the end. Agreement is the largest difference relative to the largest value.

| Option | Base test | Result |
|---|---|---|
| `soln_method="itsol"`, `"it3dv"` | 2, 3 | Run. With `precond="lu"` the current agrees with `direct` within 3e-6. With `precond="ilut"` and `gmres_tol=1e-5` it is off by 18-58% in test 3 (small net current; `f` agrees to 2e-7), with `gmres_tol=1e-10` within 3e-5. |
| `soln_method="it3drv"` | 7, 3 | Now cases `7i` and `3i` of `run_cases.py`. `lu` and `ilut` agree within 3e-5 in current. Agrees with split transport as `dtr` falls, see below. |
| `soln_method="itsol"` | 5 | Now case `5i`. `lu` and `ilut` agree within 1e-7. |
| `ncoef=3` | 1.0, 3 | Was NaN after 2 steps. Fixed, c[386]. |
| `soln_method="itsol1"` | 2 | Runs with `precond="lu"`, same results as `itsol`. **Stops** with `ilut`: no convergence. |
| One surface, `lrz=lrzmax=1` | 1.0, 2, 3, 6 | Never started before c[391]. Tests 1.0, 2 and 6 run, serial and 3 ranks agree within 1e-3. **Test 3 stops** with a division by zero in `urfchief`: RF ray tracing with one surface has never worked. |
| `ampfmod="enabled"` | 2 | Runs. The field falls from 9.17e-5 to 6.5-9.0e-5 V/cm in 2 steps. Not checked against theory. |
| `cqlpmod="enabled"` | 2 | Runs with `lrz=lrzmax=1`, `taunew="disabled"`, `rya(1)=0.4`. The recipe in `cqlinput_help` does not work as written: `lrzmax>1` stops in `tdrmshst` unless there are more than 3 surfaces, and `taunew` is not mentioned. On test 1.0 it stops for lack of trapped-region resolution. |
| `vlhmod="enabled"` | 2 | Runs and changes the current by 0.4%. |
| `vlfmod="enabled"` | 2 | Runs with the lower-hybrid settings already in that file. **Stops for every electron-cyclotron case I tried** near resonance ("can't find resonance region", `urfwrong(7)`), in all versions back to d421bc3. |
| `rdcmod="format1"` | ITER | Runs. |
| `relativ="fully"` | 1.0 | Runs. Current differs by 11% and the runaway rate by 39% from `relativ="disabled"`, as may be expected. Not checked against a reference. |
| `knockon="enabled"`, `nonko=0` | 1.0, 6 | Runs. Too few steps for an avalanche, effect below 1e-4. |
| `bootcalc="method1"` | 2 | Runs. |
| `npa_diag="enabled"` | 5 | Runs. |
| `implct="disabled"` | 2 | Runs, also with MPI (17% wrong there before c[391]), but the current differs by 58% after 2 steps. Expected to some degree from operator splitting; not studied. |
| Restart, `nlrestrt="ncdfdist"` | 1.0 | Works: the first step after a restart equals step 9 of the continuous run in current, energy and density to the 5 digits compared. |
| `efiter="enabled"` | 2 | Runs, as `efit` in `trial_runs.py`. In the audit it gave NaN, because my input did not define the target current. |

### `it3drv` against split transport
Test 7 (first run) to the same end time, both on the uniform pitch-angle mesh (`tfac=-1`, which the code sets for `it3drv`) and with constant time step (`nondtr1` switched off). Total toroidal current at the edge:

| `dtr` (ms) | split | `it3drv` | difference |
|---|---|---|---|
| 0.2 | -2.305 | -3.030 | 0.724 |
| 0.1 | -2.311 | -2.916 | 0.606 |
| 0.05 | -2.446 | -2.827 | 0.381 |
| 0.025 | -2.577 | -2.769 | 0.192 |
| 0.0125 | -2.658 | -2.733 | 0.075 |

Without the pinch (`difusr=1e4`) the difference is 0.026, 0.014 and 0.0075 for 0.2, 0.05 and 0.025 ms. So both solve the same equations, and the 32% difference at the time step of the test is splitting error. These numbers are from before c[387], which changes `it3drv` by 0.1 to 0.5%.

## Largest reachable areas no run enters

| Area | Lines | Suggested case |
|---|---|---|
| `adc*` atomic data (ADPAK tables) | 951 | known run with impurity radiation, or SXR with `ADPAK_data` |
| `ainpla.f`: pellet and impurity ionization states | 611 | known disruption or pellet run |
| `netcdfrw2.f`: `f3dwrite`, `f4dwrite`, `ncwritef4d` | 528 | synthetic: switch on in test 2 |
| `cfpcoefr.f`, the part not run (388 of 558) | 388 | `relativ="fully"` with 2 general species |
| `tdreadf.f`: text restart | 356 | drop, or synthetic restart test |
| `tdtravct.f`: target-density pinch | 311 | known transport run |
| `eqelpse.f`: Miller equilibrium | 282 | synthetic: compare with an eqdsk of the same shape |
| `zfreya.f`: `freyorb` orbit losses | 120 | beam case with orbit losses |
| `losscone.f`, `lossegy.f`, `losstor.f`, `lossorbm.f` | about 270 | synthetic: prescribed loss, exponential decay |
| `profiles.f`: time-dependent profiles, the part not run | 345 | synthetic: ramp between two steady states |

## Proposed tests, in order

The four modes you want kept come first. "Known" means a run with trusted results is better than a synthetic one.

| # | Test | Kind | Pass criterion |
|---|---|---|---|
| 1 | **ITER `rdcmod`** at 60x80 (1 min) and full size | known, have it | archived RF power per species, with matching Maxwellian species |
| 2 | **Solvers**: `itsol`, `it3dv` against `direct` on tests 2 and 3. Done | synthetic | current within 1e-3: 3e-6 with `precond="lu"` |
| 3 | **`it3drv`** against split transport on test 7 as `dtr` shrinks. Done | synthetic | difference falls in proportion to `dtr` |
| 4 | **Ampere-Faraday**: ohmic plasma, step in edge field | synthetic | decay time equals the resistive time of a circular case; then a known shaped case, because of the area element (see `formulation.md`, D1) |
| 5 | **CQLP**: nearly uniform field | synthetic | matches a CQL3D run on the axis surface; density conserved |
| 6 | **`vlhmod`** | synthetic | current drive efficiency against manual section 3.6; symmetric spectrum gives zero current |
| 7 | **`vlfmod`** electron cyclotron | known, please supply | none until a working input exists |
| 8 | **Collisions**: Maxwellian stays Maxwellian; density conserved; Spitzer conductivity | synthetic | 1e-10 for density, manual chapter 5 tables for conductivity |
| 9 | **`relativ="fully"`** against `"enabled"` at low temperature | synthetic | converge as T/mc2 falls |
| 10 | **Knock-on**: avalanche growth rate | known (Harvey 2019) or Rosenbluth-Putvinski formula | growth rate within a few percent |
| 11 | **Beam**: `cqlinput_nstx_freya` | known, needs `g128742.00335` | deposition profile from the original run |
| 12 | **Restart** | synthetic | split run equals continuous run at constant `dtr` |
| 13 | **Power balance** in tests 3 and 5 | synthetic | RF power equals collisional plus edge loss plus dW/dt |

Every new test should also run under MPI and be compared with serial.
