# Formulation: open items

The code against the CQL3D manual, Harvey 2019 (Ampere-Faraday), Petrov 2016 (zero-orbit-width parts), `cqlinput_help`, and cql3d-m for FREYA. Checked against the Fortran 90 source on 2026-12-28.

**How to read it.** D = differs from the documents or from physics, S = switch or input trap. Numbers are those of the original audit; missing ones are fixed, see c[366]-c[376] in `a_change.h`. "Confirmed" means I checked the source, and the numbers where given. "Reviewer" means one read-only reviewer reported it and I did not check it.

## Your decision

| ID | What | Where | Effect |
|---|---|---|---|
| D7 | Bounce time: first half-cell doubled with `taunew="enabled"` | `baviorbt.f90:193,340` | tau 1.8% high in tests 1.0 and 6. Deliberate, c[169]; is it still wanted? |
| D8 | Meaning of `fbcur`. cql3d-m redefined it as the neutral power fraction; here `bneut=ie*beff*bion` | `freya.f90`, search `fbcur` | Beam power per energy component. The help text is ambiguous. I would follow cql3d-m |
| D29 | Ion temperature-gradient term of the bootstrap current multiplied by 0 (`jhirsh=99`) | `tdboothi.f90:400` | Looks deliberate, no reason given |
| D34 | Phenomenological loss factor is 0 for passing particles | `lossegy.f90:64-78`, `sincosba` in `bavgmax.f90` | Intent unknown |
| D35 | Orbit width factor 0.45 in the bootstrap boundary terms | `bsl.f90:54`, `bsu.f90:70` | "Not clear why 0.45, but it gives the best fit", says the source. Not in the help |

## Questions for B. Harvey and Yu. Petrov

| ID | What | Where | Status |
|---|---|---|---|
| D18 | Nonlinear and linear coefficients do not agree as expected; open since 2005 | `cfpcoefn.f90:885-890` | Existing note in the source |
| D27 | Ampere-Faraday bootstrap term: energy from the absolute value of g, which changes sign | `ampfar.f90:47,450` | Confirmed; the author notes related trouble with density |
| D28 | Same term adds <j.B>/<B> to a midplane current: 3% near the axis, about 30% at the edge | `ampfar.f90:456-468` | Reviewer |
| D33 | Bremsstrahlung between gamma 2.3 and 16.4 uses 8(ln g - 1/6), a continuous join. The unscreened formula is 4 ln(2g) - 4/3 | `lossegy.f90:100,155` | Confirmed; up to 1.7x high near gamma 16. It cites the Physics Vade Mecum, which I could not check |

## Not confirmed, or needs an input

| ID | What | Where | Status |
|---|---|---|---|
| D16 | Partial-screening (Hesslow) terms are absent in the fully relativistic operator | `cfpcoefr.f90` | Confirmed: it uses neither `gscreen` nor `gamafac`. There is a warning with `gamafac="hesslow"` since c[435] |
| D17 | Operator-splitting boundary at v=0 | `exsweep.f90:340-350` | Reviewer |
| D21 | `vlf` stops near the electron-cyclotron resonance | `vlf.f90`, in old versions `urfwrong(7)` | Confirmed for the inputs I tried, not a regression; cause not found |
| D24 | Collisional diffusion used for normalization differs from the manual by 3.76/Zeff | `vlhd.f90:80-92` | Reviewer |
| D36 | CQLP: mirror force only with `meshy="fixed_mu"`, streaming lacks 1/gamma | `coefstup.f90:126` (`cthta` is always 0), `wptramu.f90`, `wptrafx.f90:199` | First part confirmed, second reviewer |

## Approximations, no action planned
- **D9:** the factor 1+15/(8 theta) of K2 is dropped for theta > 100: 0.37% at 1 keV, 1.9% near 5 keV, electrons. `cfpcoefn.f90:101,1026`, `cfpcoefr.f90:121`.
- **D23:** the ion resonance is non-relativistic, as the comments say but not the manual. `urfpack.f90:282`.

## Switches and input traps

| ID | What | Where |
|---|---|---|
| S1 | **Knock-on source is off if `nso=0`**, even with `knockon="enabled"` (test 3). There is a warning since c[435] | `sourcee.f90`, "Return if the number of sources" |
| S4 | `lossmode="frm_file"` cannot work: the sizes of the arrays are not known when they are allocated, and `rho_a` is not read. It stops with an error since c[436] | `losscone.f90:222-260` |
| S5 | `rdcscale(1)=1` is replaced by `pwrscale(1)`, for any `nrdc`, but not for the other files. In the help since 2026-12-28 | `ainsetva.f90:1618-1626` |
| S9 | CQLP needs `lrzmax=1`: with more surfaces and `lrz=1`, `tdrmshst` stops ("requires lrz>3"). The recipe in the help was corrected on 2026-12-28 | `tdrmshst.f90` |
| S10 | `jhirsh=0` with a surface on the axis (`rya(1)=1.e-6`, test 2) gives NaN there. The old code did the same. `jhirsh=99` works | `tdbootst.f90` |
| S12 | `rovsc_hi` in the .nc file is only updated in steps with plots and in the last step, so it depends on `noplots` | `tdoutput.f90:762`, `tdchief.f90` |
| S13 | `restp` and `restnp` in the .nc file: the first value in time (n=0) means nothing, because the field is divided by a current that is zero up to rounding. In test 2 the serial and the MPI version differ there by up to a factor of 12, and by 5e-6 at later times | `restvty.f90:78`, `ntdstore.f90:71` |

All namelist variables are in `cqlinput_help`; `check_help.py` checks this. The differences in default values it still prints are only a matter of notation.

## Other open points
- **Total pressure** (`tdtoaray.f90:85`, `tdtoarad.f90:81`) counts a species twice if it is both general and Maxwellian and `kpress` is not "disabled" for one of them. Automatically added copies have it disabled.
- **The CQLP trial run is sensitive to rounding:** compiling only `cfpcoefn` of the old code with FMA changes its current by a factor of 2 and f by 3%. The cause is not known. It cannot serve as a reference until this is understood.
- **Test 3, `nuestar` and `taueeh`** differ by 14% from the 2020 archive. Not explained.
- **cql3d-m, FREYA fix 04851e3:** `freya.f:1794` and `zfreya.f:4799,5029` there read `nconteq` through `common/params/ nconteq,nconteqn`, but that block starts with `iy,jx`. The test `nconteq.ne."psigrid"` is then always true, which is wrong for `nconteq="psigrid"`. This code does not have the error; its authors should know.

## Stopping of neutral beams
`nbstop.f90` (c[444]) has the inverse mean free path as `ne*sigma_H*(1+(Zeff-1)*S)`.

- `sigma_H`: charge exchange and ionization by ions and electrons for atoms in the ground state, from the fits of Janev, Reiter and Samm (report Juel-4105, 2003, eq. 44, 40 and 14), as in `cross_sections.py` of centrifugal-mirror-0d. Averaged over Maxwellian ions, with the speed of the beam, and electrons.
- Times the density factor of Suzuki et al., Plasma Phys. Control. Fusion 40 (1998) 2097, eq. 28, for ionization of excited atoms. Its fits for 10-100 and above 100 keV/amu are joined between 80 and 125, and below 10 keV/amu the value for 10 is used.
- `S` for the impurities He, B, C, N, O and Fe is from the same paper, for others the scaling of Olson et al. (1978), with a warning.
- **The coefficients of Suzuki come from the source of ASCOT5 (`suzuki.c`), not from the paper,** which I could not get. Please compare them once with its tables. That the result agrees with ADAS is an independent check.

Ratio to ADAS, for 1e12-2e14 cm-3 and 0.5-20 keV:

| Plasma | 5 keV/amu | 10-100 keV/amu | 150-1000 keV/amu |
|---|---|---|---|
| Hydrogen | 0.90-1.03 | 0.91-1.04 | 0.89-1.10 |
| Carbon, Zeff 1.5 | | 0.92-1.09 | |
| Carbon, Zeff 2 | | 0.94-1.14 | |
| Carbon, Zeff 3 | | 0.97-1.21 | 0.87-1.14 |
| Oxygen, Zeff 3 | | up to 1.20 | |

Without the density factor, the stopping would be 25-30% too weak at 1e14 cm-3 and 70 keV/amu or more. Whole runs with 1e6 particles, against ADAS with its mistake (c[445]) corrected:

| | Test 5, 75-81 keV, 6.7e13 cm-3 | NSTX-like case, carbon |
|---|---|---|
| Fraction of the full-energy beam deposited | same within 0.0002 | 0.865, ADAS 0.884 |
| Birth density where above 20% of its maximum | up to 7% higher in the innermost zones, rms 4.5% | within 1.4% |

Decision of 2026-12-29: this is close enough, and ADAS was removed, since its data may not be passed on with a code. Large errors for impurities at high Zeff are accepted.

## The archived ITER run is not a reference
It leaves out the l=0 collision term between He3 and T, and of each with itself, because its input has no Maxwellian copies of them. With the copies, which the code now adds itself, He3 net power is 5.73 MW instead of 6.42 MW, and RF power to He3 7.84 instead of 7.72 MW. Its namelist is also misread without a message by the present code, since array sizes have grown. `iter_input.py` corrects both.

## Where the manual is wrong and the code is right (reviewers)
Signs in 3.1 and 3.4; R0 means `rmag`; E and F in 3.10; lambda in 2.13; the 1/symm factor in 3.33 and 3.34; synchrotron terms 3.43-3.45; prefactor and pinch sign in 3.48. The ADI chapter no longer describes the default solver.

## What matches (reviewers)
2.11-2.20 (bounce averages and mesh), 3.10-3.13 and 3.16 (collision integrals), 3.23-3.29 and 3.35-3.37 (quasilinear RF), 3.46-3.47, and the structure of 3.48 (radial diffusion).
