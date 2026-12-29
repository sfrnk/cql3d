# Test coverage

State of 2026-12-28. Two sets of runs exist:
- **Regression tests** 1.0 to 7, with 7i, 3i and 5i for the iterative solvers. `check_results.py` compares them with reference results. They run 51% of the lines.
- **Trial runs**, `trial_runs.py`: 41 runs, the regression tests and 30 other settings. They are compared with an earlier version, so they show changes, not whether results are right.

A line that ran is not a line that was checked.

## What no run enters

All trial runs with the serial version run 27,612 of 41,864 executable lines (66%). They do not enter 143 of 606 routines; 126 of these (5,494 lines) are in the code itself, the others in libraries. In the conversion to Fortran 90 only the first step was checked for routines that no run enters (same compiled code); after that the compiler checked the calls. Among the largest are:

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
| `tdinlegw.f90`, `tdtscinp.f90` | 283 | Legendre weights, input for TSC |
| `dskout.f90`: `read_data_files` | 131 | NIMROD data |
| `cfpcoefn.f90`: `cfp_integrals_*` | 129 | tables of collision integrals |
| `baviorbt.f90`, `lossegy.f90`, `lossorbm.f90` | 205 | orbit shift and loss models |
| `achief1.f90` | 107 | `lrzmax=1` |

`python3 audit/coverage.py` has the full list. Large parts not run inside of routines that are: `ainsetva` (403 of 832 lines), `profiles` (344 of 590, time-dependent profiles), `tdreadf` (257 of 314, restart), `cfpcoefr` (214 of 369, more than one general species).

## Gaps in the regression tests
- **Knock-on electrons are not tested.** Tests 1 and 6 set `knockon="enabled"` with `nonko=10000`. Test 3 sets `nonko=0`, but also has `nso=0`, and `sourcee.f90` then returns before `sourceko` is called, without a warning.
- **Not in them either:** Ampere-Faraday, CQLP, `vlh`, `vlf`, `relativ="fully"`, beams, restart. All are in the trial runs.
- **The CQLP trial run is no exact test:** its currents differ by up to 95% between LU solvers with the same equations. So a difference there does not show an error. Why roundoff matters so much was not studied.
- **Test 4** is the only one with `eqsym="none"`. Its `genray.nc` is not in the repository; `run_cases.py` rebuilds one from the archived `MAST_test.0_krf001.nc`.

## Options that do not work, or not well

| Option | What happens |
|---|---|
| `soln_method="itsol1"` with `precond="ilut"` | Stops, no convergence (test 2). Works with `"lu"` |
| `precond="ilut"` with the default `gmres_tol=1e-5` | Currents wrong by 18-58% in test 3; within 3e-5 with `1e-10`. `"lu"` is within 3e-6 with the default |
| One surface, `lrz=lrzmax=1`, with ray tracing (test 3) | Division by zero in `urfchief`. Has never worked. Without RF (test 2) it runs |
| `vlfmod="enabled"` for electron cyclotron waves | Stopped in every case I tried near resonance, `urfwrong(7)`, also in old versions. The lower-hybrid settings of test 2 run |
| `cqlpmod="enabled"` as described in `cqlinput_help` | Stops: `lrzmax>1` needs more than 3 surfaces, and `taunew="disabled"` is not mentioned. With `lrz=lrzmax=1`, `taunew="disabled"`, `rya(1)=0.4` test 2 runs |
| `implct="disabled"` | Runs, but in test 2 the current differs from the implicit solver by about its own size after 2 steps. Expected to some degree from operator splitting; not studied |
| `jhirsh=0` with a surface on the axis | NaN there, and with plots the run never ends (S10 in `formulation.md`) |
| `frmod="enabled"`: `hibrz` (hot ion birth rate) | Missing in the netCDF output, without a message: `hibr_dims(1)` is never set in `netcdfrw2`, so the definition fails. Not changed, since it would add a variable to the output |
| `npskip>1` with `iexcit=0` | `inject_old` uses `isol`, `tenter` and `texit` without a value for particles that follow the orbit of the one before. With `npskip=1`, the default, this is not reached |
| `ngauss=9` without `cqlpmod="enabled"` | NaN. Use 1 to 6 or 20 |

These run, but nothing says whether they are right: `ampfmod` (the field falls from 9.17e-5 to 6.5-9.0e-5 V/cm in 2 steps of test 2), `relativ="fully"` (current differs by 11% and runaway rate by 39% from `"disabled"` in test 1.0), knock-on electrons (too few steps for an avalanche), `vlhmod`, `bootcalc="method1"`, `npa_diag`, `efiter`.

## Radial transport against a 1D diffusion equation
`audit/diffusion_test.py`, since c[416]. With D independent of velocity, the density must follow the 1D equation. Particles left after 200 ms, D=1 m2/s, edge density held: 0.539 (1D), 0.541 (both solvers); before c[414] 0.605 (split) and 0.854 (`it3drv`). The profile agrees within 2.4, 0.6 and 0.05% with `iy`=80, 160, 320. `f_bc_out`=0, 0.8 and 1 agree as well, and so do H and D as two general species (test 5): 0.453 and 0.452. Since c[421] it also checks that a pinch holds the initial density of each species. Not covered by it: D that depends on velocity, `meshy="fixed_mu"`.

`audit/tolerance_test.py`, since c[422], compares `it3drv` at its default `gmres_tol` with 1e-12: energies within 0.15% in test 5 with RF and beam, and within 6e-6 in tests 3 and 7; currents within 4e-4. It cannot see an error that is the same with any `gmres_tol`. Only tests 3i, 5i and 7i can, because their references come from `ilut` in the serial version.

Two general species with `it3drv` (c[418]) were also checked by hand, with test 5 without RF and beam, `gmres_tol=1e-12`:
- Two identical species, or H and D in the other order (`kenorm=2`): the same `f` within 5e-13, in the far tail too.
- `f_bc_out=1`: both conserve particles to 1e-12.
- ITER with D=1 m2/s, 3 steps of 5 ms, `lbdry="conserv"`: density within 0.3% of split transport. With `lbdry="consscal"` it seems to differ by 5%, because that option restores the density in each step.

`relaxtsp="enabled"`, which most test inputs set, averages f over two steps and slows down any evolution in time to 2/3 with split transport. It is only right for steady states.

## `it3drv` against split transport
Test 7 (first run) to the same end time, both on the uniform pitch-angle mesh (`tfac=-1`, which the code sets for `it3drv`) and with constant time step (`nondtr1` switched off). Total toroidal current at the edge:

| `dtr` (ms) | split | `it3drv` | difference |
|---|---|---|---|
| 0.2 | -2.305 | -3.030 | 0.724 |
| 0.1 | -2.311 | -2.916 | 0.606 |
| 0.05 | -2.446 | -2.827 | 0.381 |
| 0.025 | -2.577 | -2.769 | 0.192 |
| 0.0125 | -2.658 | -2.733 | 0.075 |

Without the pinch (`difusr=1e4`) the difference is 0.026, 0.014 and 0.0075 for 0.2, 0.05 and 0.025 ms. So both solve the same equations, and the 32% difference at the time step of the test is splitting error. These numbers are from before c[387], which changes `it3drv` by 0.1 to 0.5%, and before c[414], which makes both conserve particles between surfaces.

## Proposed tests

"Known" means a run with trusted results is better than a synthetic one. Every new test should also run under MPI and be compared with serial.

| # | Test | Kind | Pass criterion |
|---|---|---|---|
| 1 | **ITER `rdcmod`**, case `iter` of `run_cases.py` | known, have it (not in git) | power per species with Maxwellian copies: He3 net 5.73 MW, RF to He3 7.84 MW |
| 4 | **Ampere-Faraday**: ohmic plasma, step in edge field | synthetic | decay time equals the resistive time of a circular case; then a known shaped case |
| 5 | **CQLP**: nearly uniform field | synthetic | matches a CQL3D run on the axis surface; density conserved |
| 6 | **`vlhmod`** | synthetic | current drive efficiency against manual section 3.6; symmetric spectrum gives zero current |
| 7 | **`vlfmod`** electron cyclotron | known, please supply | none until a working input exists |
| 8 | **Collisions**: Maxwellian stays Maxwellian; density conserved; Spitzer conductivity | synthetic | 1e-10 for density, manual chapter 5 tables for conductivity |
| 9 | **`relativ="fully"`** against `"enabled"` at low temperature | synthetic | converge as T/mc2 falls |
| 10 | **Knock-on**: avalanche growth rate | known (Harvey 2019) or Rosenbluth-Putvinski formula | growth rate within a few percent |
| 11 | **Beam**: `cqlinput_nstx_freya` | known, needs `g128742.00335` | deposition profile from the original run |
| 12 | **Restart**, now only a trial run | synthetic | split run equals continuous run at constant `dtr` |
| 13 | **Power balance** in tests 3 and 5 | synthetic | RF power equals collisional plus edge loss plus dW/dt |

Areas no run enters could be covered by: a known run with impurity radiation (`adc*`), a known pellet or disruption run (`ainpla`), a known transport run with target density, a Miller equilibrium compared with an eqdsk of the same shape, a beam with orbit losses, a prescribed loss with exponential decay (`loss*`), and a ramp between two steady states (`profiles`).
