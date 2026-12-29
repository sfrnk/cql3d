# Formulation: open items

The code against the CQL3D manual, Harvey 2019 (Ampere-Faraday), Petrov 2016 (zero-orbit-width parts), `cqlinput_help`, and cql3d-m for FREYA. Checked against the Fortran 90 source on 2026-12-28.

**How to read it.** D = differs from the documents or from physics, S = switch or input trap. Numbers are those of the original audit; missing ones are fixed, see c[366]-c[376] in `a_change.h`. "Confirmed" means I checked the source, and the numbers where given. "Reviewer" means one read-only reviewer reported it and I did not check it.

## Your decision

| ID | What | Where | Effect |
|---|---|---|---|
| D7 | Bounce time: first half-cell doubled with `taunew="enabled"` | `baviorbt.f90:193,340` | tau 1.8% high in tests 1.0 and 6. Deliberate, c[169]; is it still wanted? |
| D8 | Meaning of `fbcur`. cql3d-m redefined it as the neutral power fraction; here `bneut=ie*beff*bion` | `freya.f90:443-450` | Beam power per energy component. The help text is ambiguous. I would follow cql3d-m |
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
| D16 | Partial-screening (Hesslow) terms are absent in the fully relativistic operator | `cfpcoefr.f90` | Confirmed: it uses neither `gscreen` nor `gamafac`, and there is no message with `gamafac="hesslow"` |
| D17 | Operator-splitting boundary at v=0 | `exsweep.f90:340-350` | Reviewer |
| D21 | `vlf` stops near the electron-cyclotron resonance | `urfwrong(7)`, `vlf.f90:553` | Confirmed for the inputs I tried, not a regression; cause not found |
| D24 | Collisional diffusion used for normalization differs from the manual by 3.76/Zeff | `vlhd.f90:80-92` | Reviewer |
| D36 | CQLP: mirror force only with `meshy="fixed_mu"`, streaming lacks 1/gamma | `coefstup.f90:126` (`cthta` is always 0), `wptramu.f90`, `wptrafx.f90:199` | First part confirmed, second reviewer |

## Approximations, no action planned
- **D9:** the factor 1+15/(8 theta) of K2 is dropped for theta > 100: 0.37% at 1 keV, 1.9% near 5 keV, electrons. `cfpcoefn.f90:101,1026`, `cfpcoefr.f90:121`.
- **D23:** the ion resonance is non-relativistic, as the comments say but not the manual. `urfpack.f90:282`.

## Switches and input traps

| ID | What | Where |
|---|---|---|
| S1 | **Knock-on source is silently off if `nso=0`**, even with `knockon="enabled"` (test 3) | `sourcee.f90`, "Return if the number of sources" |
| S4 | Loss file opened by the literal name `lossfile(k)`; arrays allocated before their size is read | `losscone.f90:224-255` |
| S5 | `rdcscale(1)=1` is replaced by `pwrscale(1)`, for any `nrdc`, but not for the other files. In the help since 2026-12-28 | `ainsetva.f90:1618-1626` |
| S6 | `freyasou` divides by `curnorm` with only a warning if it is 0 | `freyasou.f90:542-554` |
| S9 | CQLP needs `lrzmax=1`: with more surfaces and `lrz=1`, `tdrmshst` stops ("requires lrz>3"). The recipe in the help was corrected on 2026-12-28 | `tdrmshst.f90` |
| S10 | `jhirsh=0` with a surface on the axis (`rya(1)=1.e-6`, test 2) gives NaN there. With plots the run then never ends, because PGPLOT hangs on NaN. The old code did the same. `jhirsh=99` works | `tdbootst.f90` |
| S11 | `pause` if the search for a point fails with `eqsource="miller"`: a batch job would wait | `eqelpse.f90:528` |
| S12 | `rovsc_hi` in the .nc file is only updated in steps with plots and in the last step, so it depends on `noplots` | `tdoutput.f90:762`, `tdchief.f90:1221` |
| S13 | `restp` and `restnp` in the .nc file: the first value in time (n=0) means nothing, because the field is divided by a current that is zero up to rounding. In test 2 the serial and the MPI version differ there by up to a factor of 12, and by 5e-6 at later times | `restvty.f90:78`, `ntdstore.f90:71` |

68 namelist variables are not in `cqlinput_help`; 48 of them are read but never used, like 26 others that are in it. The 20 that are used: `epar`, `eper`, `f3d_format`, `ichkpnt`, `itime`, `mf`, `mtorloss`, `nchgdy`, `nlotp1`, `nouthx`, `npat`, `ntorloss`, `numixts`, `pltlos`, `psicutoff`, `regy`, `src_nbi_e`, `updown`, `vlfprpmn`, `vlfprpmx`. `check_help.py` lists all. The differences in default values it still prints are only a matter of notation.

## Other open points
- **Total pressure** (`tdtoaray.f90:85`, `tdtoarad.f90:81`) counts a species twice if it is both general and Maxwellian and `kpress` is not "disabled" for one of them. Automatically added copies have it disabled.
- **The CQLP trial run is sensitive to rounding:** compiling only `cfpcoefn` of the old code with FMA changes its current by a factor of 2 and f by 3%. The cause is not known. It cannot serve as a reference until this is understood.
- **Test 3, `nuestar` and `taueeh`** differ by 14% from the 2020 archive. Not explained.
- **cql3d-m, FREYA fix 04851e3:** `freya.f:1794` and `zfreya.f:4799,5029` there read `nconteq` through `common/params/ nconteq,nconteqn`, but that block starts with `iy,jx`. The test `nconteq.ne."psigrid"` is then always true, which is wrong for `nconteq="psigrid"`. This code does not have the error; its authors should know.

## The archived ITER run is not a reference
It leaves out the l=0 collision term between He3 and T, and of each with itself, because its input has no Maxwellian copies of them. With the copies, which the code now adds itself, He3 net power is 5.73 MW instead of 6.42 MW, and RF power to He3 7.84 instead of 7.72 MW. Its namelist is also misread without a message by the present code, since array sizes have grown. `iter_input.py` corrects both.

## Where the manual is wrong and the code is right (reviewers)
Signs in 3.1 and 3.4; R0 means `rmag`; E and F in 3.10; lambda in 2.13; the 1/symm factor in 3.33 and 3.34; synchrotron terms 3.43-3.45; prefactor and pinch sign in 3.48. The ADI chapter no longer describes the default solver.

## What matches (reviewers)
2.11-2.20 (bounce averages and mesh), 3.10-3.13 and 3.16 (collision integrals), 3.23-3.29 and 3.35-3.37 (quasilinear RF), 3.46-3.47, and the structure of 3.48 (radial diffusion).
