# Formulation audit

The code (branch `audit`, 542a768 or later) against the CQL3D manual, Harvey 2019 (Ampere-Faraday), Petrov 2016 (zero-orbit-width parts), `cqlinput_help`, and cql3d-m for FREYA. **Update 2026-12-27:** items marked "Fixed" were corrected afterwards, with the change number in `a_change.h`. Line numbers are those before the fixes.

**How to read it.** "Confirmed" means I checked the source line, and the numbers where given. "Reviewer" means one read-only reviewer reported it and I did not check it. D = differs from the documents or from physics, S = switch or input trap, M = the manual is wrong and the code is right.

## Needs a decision or a fix first

| ID | What | Where | Effect | Status |
|---|---|---|---|---|
| D1 | **Ampere-Faraday area element.** `dlpsii*drpmconz` lacks the factor (R0 Bp0)/(R Bp) | `tdrmshst.f:420`, `ampfar.f:607-615` | Sums to 0.67-0.70 of the true area for the ITER, g096143 and g122080 equilibria, down to 0.47 locally near the edge. The induced field is too small, so current decays too fast in shaped plasmas. | Confirmed by my own integration. **Fixed** c[370] |
| D2 | **Outermost radial bin too small**, from a moved `endif` in a1ea4e9 | `tdrmshst.f`, "YuP[2021-02-26] Moved this if" | Last `dvol` -10% in test 5, -4.2% in ITER; integrated powers up to 8% | Confirmed: moving it back restores the 2020 values. **Fixed** c[366] |
| D3 | **`pol`, `z`, `bbpsi` scrambled in the .nc file** | `ainalloc.f:500,516,524` against `netcdfrw2.f:2623,2643,2648` | Any script reading them is wrong | Confirmed. **Fixed** c[367] |
| D4 | **FREYA zone lookup.** `eqpsi` is even in psi, but looked up by sqrt(psi) | `zfreya.f:4914,5144,5292`, `freya.f:1416` | Beam test: absorbed power +5% when corrected, axis source -11%, mid-radius +10-13%. Indicative only (stand-in equilibrium) | Confirmed; fixed in cql3d-m 04851e3. **Fixed** c[371] |
| D5 | **Zeff counts a species twice** if it is both general and Maxwellian, `izeff="backgrnd"` | `diaggnde.f:501-513`, `ainpla.f:88-98` | ITER 1.040 -> 1.053. Used in resistivity, bootstrap, SXR, NPA, FREYA. `izeff="ion"` avoids it | Confirmed. **Fixed** c[368] |
| D6 | **v=0 boundary with `lbdry="conscalm"`** is missing from the conditions | `impavnc0.f:592-593,1596` | f(v=0) varies 2-5% with pitch angle in test 6, exactly 0 with other settings | Confirmed; fixed in cql3d-m. **Fixed** c[369] |
| D7 | **Bounce time: first half-cell doubled** with `taunew="enabled"` | `baviorbt.f:216,384` | tau 1.8% high at tests 1.0 and 6. Deliberate, `a_change.h` [169] | Confirmed; please confirm it is wanted |
| D8 | **`fbcur` meaning.** cql3d-m redefined it as the neutral power fraction; here `bneut=ie*beff*bion` | `freya.f:453` | Beam power per energy component | Confirmed difference; the help text is ambiguous |

## The archived ITER run
- **Its own version reproduces it.** 83cd084 on your input gives `f` within 4e-7 and current within 1e-7. (That serial build writes zeros for the first species in `powers`; the present code does not.)
- **It has no l=0 collision term between He3 and T, or of each with itself.** `colmodl=3` leaves that term to a Maxwellian copy of the species (`cfpcoefn.f`, "Skipping P_0 term"), and the input has none. The 2021 code did not check; the present code stops in `ainspec`.
- **Adding the copies** (what `iter_input.py --duplicates` does) changes the full-size result: He3 power to Maxwellian ions -1.16 -> -1.98 MW, He3 net 6.42 -> 5.73 MW, RF to He3 7.72 -> 7.84 MW. Densities of the copies equal the general species.
- **The code itself has not drifted here.** With identical input, 83cd084 and the present code agree in `f` to 1e-6 (60 surfaces, 100x150). Bin D2 is the known exception in volume integrals.
- Full-dump namelists from old versions are misread silently: `njenea` and `nbctimea` have grown, so 2-D arrays such as `ENEIN` shift. `iter_input.py` corrects this.

## Collisions, mesh and numerics

| ID | What | Where | Status |
|---|---|---|---|
| D9 | Drops the factor 1+15/(8 theta) of K2: 0.37% at 1 keV, 1.9% near 5 keV, electrons | `cfpcoefn.f:78-79,1400-1401`, `cfpcoefr.f:103-104` | Confirmed |
| D10 | Fully relativistic operator has no odd-m skip in the trapped region and symmetrizes with absolute values | `cfpcoefr.f:792-840`, compare `cfpcoefn.f:949` | Confirmed; effect not measured. **Fixed** c[373]; no effect above 1e-5 in test 3 with `relativ="fully"` |
| D11 | Tests `l.eq.lz` instead of `lz_bmax(lr_)` for `eqsym="none"` | `cfpleg.f:71` | Confirmed; effect not measured (test 4). **Fixed** c[373]; test 4: up to 0.4% in f, 2% in powers, conservation error 3x smaller |
| D12 | Orbit loss rate uses u, not u/gamma | `coefload.f:28` | Confirmed; losses too fast by gamma. **Fixed** c[374] |
| D13 | Latent index errors: density of surface 1 only; `bavdn` index; `kelecg.gt.1` | `bavdens.f:80`, `cfpcoefr.f:261` against 290, `cfpgamma.f:166` | Confirmed in source, not triggered in tests. **Fixed** c[373], with three more errors in `locquas`: no density bin by default, copies counted twice, no ion charge |
| D14 | `kfield(0)` written if only one general species has a copy (`colmodl=0`) | `ainspec.f` ~190 | Confirmed; fixed in cql3d-m b881941. **Fixed** c[372] |
| D15 | Four Xe values assigned to a 0:54 pointer array | `ainpla.f:237` | Confirmed. **Fixed** c[374] |
| D16 | Partial-screening (Hesslow) terms absent in the fully relativistic operator | `cfpcoefr.f` | Reviewer |
| D17 | Operator-splitting boundary at v=0 | `exsweep.f:323-324` | Reviewer |
| D18 | Open since 2005: nonlinear against linear coefficients | `cfpcoefn.f:1267` | Existing note in the source |

## RF

| ID | What | Where | Status |
|---|---|---|---|
| D19 | Perpendicular `vlh` option builds `cqlc`, `cqle`, `cqlf` from `cqlb` instead of from themselves | `vlh.f:97,99,101` | Confirmed; wrong once more than one mode or poloidal point adds up. **Fixed** c[375] |
| D20 | `vlh` trapped region takes half of one side instead of averaging both | `vlh.f:113-123` | Confirmed; only right for a spectrum with v_par > 0. **Fixed** c[375]; RF power 27% different for a symmetric spectrum |
| D21 | `vlf` stops near the electron-cyclotron resonance | `urfwrong(7)` | Confirmed for the inputs I tried, not a regression; cause not found |
| D22 | No Bessel functions set for negative harmonics | `urfbes.f:101-108` | Confirmed in source. **Fixed** c[375], also in `vlfsetup.f`; before, an endless loop for nharm=-2 |
| D23 | Ion resonance is non-relativistic | `urfpack.f:277-290` | Confirmed; stated in the comments, not in the manual |
| D24 | Collisional diffusion used for normalization differs from the manual by 3.76/Zeff | `vlhd.f:73` | Reviewer |
| D25 | `med_size4` used but never set | `rdc_multi.f:496,536` | Confirmed; only on the median-filter path, which no run enters. **Fixed** c[375]; the window was also wrong from the second surface on, writing out of bounds |

## Field, transport, losses, bootstrap

| ID | What | Where | Status |
|---|---|---|---|
| D26 | nu* uses r/a with a poloidal field already scaled by a, so it is too small by about a^2 | `tdbootst.f:128,131` (`jhirsh=0`) | Confirmed. **Fixed** c[376]; now within 10% of `starnue` |
| D27 | Ampere-Faraday bootstrap term: energy from the absolute value of g, which changes sign | `ampfar.f:29,79,447` | Confirmed; the author notes related trouble with density |
| D28 | Same term adds <j.B>/<B> to a midplane current: 3% near the axis, about 30% at the edge | `ampfar.f:453-456` | Reviewer |
| D29 | Ion temperature-gradient term multiplied by 0 (`jhirsh=99`) | `tdboothi.f:423` | Confirmed; looks deliberate, no reason given |
| D30 | Pinch of type case3nn has an extra `h_r` for l >= 2 | `tdtravct.f:382-383` | Confirmed. **Fixed** c[376], also a missing volume ratio; test 7 with `it3drv` holds density to 10% in 3 steps instead of losing 60-80% |
| D31 | `sfu` has `+d_r*f1l` where `sfup` and the solver have minus | `trans.h` | Confirmed; affects flux diagnostics and ADI, not the default solution. **Fixed** c[376]; the particle balance check now closes to 1e-13 |
| D32 | Coulomb logarithm uses keV instead of eV | `tdtrdfus.f:400` | Confirmed; a 2022 comment says so. **Fixed** c[376] |
| D33 | Bremsstrahlung between gamma 2.3 and 16.4 uses 8(ln g - 1/6), a continuous join. The unscreened formula is 4 ln(2g) - 4/3 | `lossegy.f:92,149` | Confirmed; up to 1.7x high near gamma 16 |
| D34 | Phenomenological loss factor is 0 for passing particles | `lossegy.f:65`, `bavgmax.f:70-95` | Confirmed; intent unknown |
| D35 | Orbit width factor 0.45 in the bootstrap boundary terms | `bsl.f:40`, `bsu.f` | Confirmed; undocumented |
| D36 | CQLP: mirror force only with `meshy="fixed_mu"`, streaming lacks 1/gamma | `coefstup.f:116`, `wp*` | First part confirmed, second reviewer |

## Switches and input traps

| ID | What | Where | Status |
|---|---|---|---|
| S1 | **Knock-on source is silently off if `nso=0`**, even with `knockon="enabled"` (test 3) | `sourcee.f:40` | Confirmed, undocumented |
| S2 | `eseswtch` can never act: two routines need opposite values of `sbdry` | `tdchief.f:358`, `ainsetva.f:1451` | Confirmed |
| S3 | `ampferr` is read, never used. `nampfmax` default is 2, documented 3 | `aindflt.f:41` | Confirmed |
| S4 | Loss file opened by the literal name `lossfile(k)`; arrays allocated before their size is read | `losscone.f:333` | Confirmed |
| S5 | Documented `nrdc=1` condition for `rdcscale` is not checked | `ainsetva.f:1759-1765` | Confirmed |
| S6 | `freyasou` divides by `curnorm` with only a warning if it is 0 | `freyasou.f:578` | Confirmed |
| S7 | `CMPIINSERT_STARTTIMESTEP` matches no block | `tdchief.f` | Confirmed |
| S8 | Default values differ from the help: `roveram`, `ineg`, `nampfmax`, `nrskip`, `soucoord`, `pltso`, `ranseed` | run `check_help.py` | Confirmed by script |
| S9 | The CQLP recipe in the help does not run as written | see `coverage.md` | Confirmed |

About 30 namelist variables are not in `cqlinput_help`, and about as many are read but never used. `check_help.py` lists them.

## Where the manual is wrong and the code is right (reviewers)
Signs in 3.1 and 3.4; R0 means `rmag`; E and F in 3.10; lambda in 2.13; the 1/symm factor in 3.33 and 3.34; synchrotron terms 3.43-3.45; prefactor and pinch sign in 3.48. The ADI chapter no longer describes the default solver.

## What matches (reviewers)
2.11-2.20 (bounce averages and mesh), 3.10-3.13 and 3.16 (collision integrals), 3.23-3.29 and 3.35-3.37 (quasilinear RF), 3.46-3.47, and the structure of 3.48 (radial diffusion).

## Not fixed, and why
- **Your decision:** D7 (bounce time), D8 (`fbcur`), D29, D34, D35 (look deliberate, no reason documented).
- **Ask B. Harvey and Yu. Petrov:** D33. The bremsstrahlung formula was built to join smoothly at both ends and cites the Physics Vade Mecum, which I could not check. D27, where the author's own notes report trouble.
- **Approximation, not an error:** D9. **Stated in the code or open since 2005:** D18, D23.
- **Not confirmed by me:** D16, D17, D24, D28, second part of D36.
- **Needs a working input:** D21.

## Found while fixing
- **cql3d-m, FREYA fix 04851e3:** `freya.f:1794` and `zfreya.f:4799,5029` read `nconteq` through `common/params/ nconteq,nconteqn`, but that block starts with `iy,jx`. The test `nconteq.ne."psigrid"` is then always true. That is right for the default and wrong for `nconteq="psigrid"`. Here the variable comes from `comm.h`.
- **Total pressure** (`tdtoaray.f`, `tdtoarad.f`) still counts a species twice if it is both general and Maxwellian and `kpress` is not "disabled" for one of them. Automatically added copies have it disabled.
- **`tdtranspn.f:227,254`** treats only `lbdry="conserv"` specially at v=0, not "consscal" or "conscalm".
- **CQLP trial case is sensitive to rounding:** compiling only `cfpcoefn.f` of the old code with FMA changes its current by a factor of 2 and f by 3%. The cause is not known. It cannot serve as a reference case until this is understood.
- **Ampere-Faraday, `restp` and `restnp`:** serial and MPI results differ by 86%, in the old code too. Fields and currents agree to 1e-7 to 1e-8.
- **Innermost surface on the axis** (`rya(1)=1.e-6`, test 2): `jhirsh=0` bootstrap gives NaN there, as before.

## Checked and not a problem
- "`simplbn1/2` has no trapped loss": `ainsetva.f:957-969` resets them, only the help text is off.
- The `sourcee` fix for n=1 in cql3d-m is already here (`achiefn.f:93-97`).
- The cql3d-m `h_r` fix concerns `radcoord="sqpolflx"`, which the help says is not set up for transport.

## Not explained
Test 3 `nuestar` and `taueeh` differ by 12% from the 2020 archive. Not investigated further.
