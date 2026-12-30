# What changed since version git_cql3d_251215.2

For users who have results or input files from the original code (version `git_cql3d_251215.2` and before). The present version is `cql3d_turbo_261230.1`: the code is now called CQL3D Turbo. The c-numbers are entries in `docs/a_change.h`, which have the details.

## Speed and memory

ITER case, 300 x 600 x 60 surfaces, two general species, one time step, i9-13900H:

| | Time | Memory |
|---|---|---|
| Before, 3 MPI ranks | 224 s | 20 GB |
| Now, 1 rank x 10 threads | 4.0-4.4 s | 3.9 GB |

Runs with many rays gain most. EAST LH case, 400 rays x 10000 elements, 96 surfaces, 250 x 400, 35 steps, 1 rank x 10 threads:

| | Time | of which RF | Memory |
|---|---|---|---|
| Before c[458] | 3159 s | about 3080 s | |
| Now | 75 s | 6.1 s | 4.0 GB |

The equations and their discretization are the same, except for the corrections below. More in [performance.md](performance.md).

## Results that are different now

If you have results that depend on one of these, decide whether to repeat the run. Sizes were measured in the test named, and can be larger or smaller in other cases.

### Most runs

| Affected | What was wrong | Size | Entry |
|---|---|---|---|
| Runs with 3 or more surfaces | Volume and area of the outermost radial bin too small, in versions from 2021-02-26 on | 4-10% of that bin, 1% in tests 2 and 3; integrated powers up to 8% too small | c[366] |
| `lbdry="conserv"` (the default), `"consscal"`, `"conscalm"` | Density was not exactly conserved at v=0 | Powers 1.3% in test 7, current 0.7% in test 5, below 1e-4 in the other tests | c[415] |
| Scripts that plot `fl` against `xl` from the .nc file | `xl` was shifted by one point: value i of `fl` belonged to `xl[i+1]`. `plot_cql3d.py` corrects old files | One mesh point in u_parallel | c[449] |
| Scripts that read `pol`, `z`, `bbpsi` from the .nc file | Values scrambled for all surfaces but the first, in versions from 2021-04-09 on | Not usable | c[367] |

### Certain options

| Affected | What was wrong | Size | Entry |
|---|---|---|---|
| **Knock-on electrons** with `pltprpp="enabled"` and several surfaces | The plots changed a mesh that the source uses, so the source was wrong after the first plot | Factors of 2 to 3 on some surfaces | c[401] |
| **Radial transport**, `transp="enabled"` | Particles were not conserved between surfaces (`meshy="fixed_y"`) and at v=0 | Test 3, D = 1 m2/s, after 200 ms: 12% too many particles left with splitting, 58% with `it3drv` | c[414], c[415] |
| **Radial transport with `radcoord`** other than `"sqtorflx"` | The radius in cm was not that of the toroidal flux. `"polflx"`, `"sqpolflx"`: 0 to 1, so D was too large by the square of the minor radius in cm. Now every `radcoord` gives the same result on the same surfaces | `"polflx"`, `"sqpolflx"`: not usable. Test 3, D = 1 m2/s, after 40 ms: density on the axis 1% (`"sqarea"`), 2% (`"sqvol"`) and 13% (`"rminmax"`) off. Test 7 (`"sqarea"`): current density 2.5% | c[455] |
| **NPA diagnostic** with `ipronn="exp"` and an eqdsk | The neutral density was made with `radmin` of `cqlinput`, not with the size of the plasma | Test 5, `radmin=250.` for a plasma of 83 cm: flux too small by a factor of 4000 or more | c[456] |
| **Radial pinch**, `pinch` other than `"disabled"` | The density drifted away from the profile it should hold; the options with "n" transported `f` twice in each step | Test 3, 10 steps: density off by 6-12%, now 0.8% or less with splitting | c[376], c[421] |
| **`soln_method="it3drv"`, `"it3dv"`, `"itsol"`** | The iterations stopped too early. `it3drv` also left out radial terms at v=0 | Currents wrong by 34-58% in test 3 | c[387], c[395] |
| **Ampere-Faraday**, `ampfmod="enabled"` | Area between flux surfaces about 30% too small in shaped plasmas, so the induced field was too small | Current decays too fast | c[370] |
| **Neutral beams (FREYA)**, all runs | Other cross sections (see below) and random numbers. Next to the magnetic axis ions went to the wrong zone with `iexcit<=0`, the default | Test 5: NBI power density up to 11% different from the cross sections; 3-5% too few ions in the innermost zone | c[443]-c[445] |
| Several neutral beams with `bptor` | The source had wrong shares of the beams: all particles counted the same | Test 5, beams of 0.90 and 4.13 MW: NBI power density up to 9% off, current 5% | c[445] |
| Neutral beams with ADAS, `iexcit=5` | Collisions were left out where ADAS has larger cross sections than the fit of 1974 | NSTX-like case: up to 10% too few ions born in the core | c[445] |
| Neutral beams that apertures cut | Current in the plasma too high | `fap*fwall` of the beam current | c[445] |
| **Neutral beams (FREYA)**, `nconteq` other than `"psigrid"` (the default) | Beam ions were born with the plasma parameters of a wrong surface | NSTX-like case: absorbed power +5% when corrected, source on the axis -11%, at mid-radius +10 to 13% | c[371] |
| `izeff="backgrnd"` with a species both general and Maxwellian | Zeff counted this species twice | ITER 1.040, correct 1.053; test 7: 3.5, correct 6 | c[368] |
| `lbdry="conscalm"` | At v=0 each pitch angle was solved separately | f(v=0) varied by 2-5% with pitch angle | c[369] |
| `eqsym="none"` | Trapped particles left out of the Legendre coefficients at one point | Test 4: f 0.4%, powers 2% | c[373] |
| `relativ="fully"`; `locquas="enabled"` | Odd Legendre orders for trapped particles; electron density and an index | Not measured | c[373] |
| `lossmode` with orbit losses | Loss rate too high by the relativistic factor gamma | 1e-6 in test 5; matters for relativistic electrons | c[374] |
| `jhirsh=0` (bootstrap current) | Collisionality nu* too small by about the square of the minor radius in cm | nu* was wrong by orders of magnitude | c[376] |
| Radial diffusion that depends on the mean free path | Coulomb logarithm with the temperature in keV instead of eV | About half of the correct value | c[376] |
| `vlhmod="enabled"` | Trapped particles got half the diffusion of one side; `vlhprprp="perp"` used the wrong coefficients | RF power 27% different for a symmetric spectrum | c[375], c[397] |
| Negative harmonics (`nharm<0`) with ray tracing or `vlfmod` | Bessel functions not set | No diffusion, or a run that never ends | c[375] |
| `rdc_clipping="enabled"` | Wrong window from the second surface on, also written outside of the array | Not measured | c[375] |
| `ncoef>1` with several surfaces | Used the matrix of another surface | NaN after two steps | c[386] |
| `implct="disabled"` with several MPI ranks | Wrong; not checked whether version 251215.2 had this error too | Powers 17% off in one run | c[391] |
| One flux surface, `lrz=lrzmax=1` (not CQLP) | One step less than `nstop` was done, and results were given for a time one `dtr` too late; the last record in the .nc file was empty | Same values, now at the right times | c[425] |
| `imp_type=7` (Xe) | Read beyond a list of values | Not measured | c[374] |
| `eqsource="miller"` | Arguments missing in calls for the .nc output | Not measured | c[397] |
| `eqsource="miller"` with transport and `f_bc_out` of 0 or more | Geometry factor `h_r` of the last surface taken at a wrong radius | 2% in `h_r` in one run | c[455] |
| `soln_method="it3drv"` with `chang="noneg"`, versions `cql3d_turbo` before 261229.4 | `gmres_tol` was too large by default, and in some runs a wrong solution was accepted, because the preconditioner was almost singular | Test 5 with diffusion: energy of one surface 1% off, in a few runs 30 to 80% | c[448] |
| One flux surface, `lrzmax=1`, `rya` in the .nc file | The file had the input variable `rya`, while the code uses `rovera(1)` | Only this variable | c[449] |
| 56 or more surfaces in test 7 | Bounce time 0/0 | NaN | c[412] |

RF output, c[461]: for ray elements after the end of a ray, where less than 1e-6 of its power is left, `salphac` in the `_krf` file is now 0, and `urfpwrc` and `urfpwrl` are not scaled. They had old values there, which mean nothing.

Missing in the `.nc` file before (c[436]): `mnemonic` and `eqdskin` with more than 64 characters, `hibrz` (hot ion birth rate), and for `npa_diag="enabled"` the energies `en_` if `nen_npa > nen` and the spectra of the last step.

Diagnostics only: the flux at the edge and the particle balance with a pinch had a wrong sign (c[376]); the file written with `difus_io="drrdrout"` often had no pinch in it (c[390]).

## Plots

**The code does not make plots any more, and needs neither PGPLOT nor X11.** There is no `.ps` file. It writes the data to the main `.nc` file, and a script makes all plots, in one PDF:

```bash
python3 python/plot_cql3d.py <mnemonic>.nc
```

- **`netcdfnm="enabled"` is needed.** An input without it, and without `noplots="enabled1"`, now stops with a message. Both are "disabled" by default, so this concerns inputs that set neither.
- **`f` is plotted for the last step only**, unless the file has more: set `netcdfshort="lngshrtf"`, and `nsave` to the steps wanted, the last one included. The `.ps` file also had the steps `nplot`. The same is true for the current and RF power against velocity (last step).
- Other steps and surfaces are chosen as before, with `nplot`, `nplt3d`, `nrskip`, `irzplt`, and the arrays with the switches `plt*`. Axes and ranges are now options of the script.
- The `.nc` file is larger if large arrays are switched on: 4·iy·jx bytes for each array, surface, species and step.

See [plot_data.md](plot_data.md). It works on `.nc` files of older versions too, with fewer pages.

## Errors and warnings

**A run that fails now ends with exit status 1, on all MPI ranks, and says why** (c[432]-c[436]). Before, most failed runs ended with status 0, like a run that worked. A script that relied on this will now see the failure. The message looks like this:

```
 >>> ERROR in tdreadf: the restart file has another mesh: iy,jx,lrz,ngen=80 120 4 1, not 80 150 4 1. ...
     MPI rank 0, thread 1
     time step n=0, flux surface l_=1
 >>> CQL3D STOPPED WITH AN ERROR <<<
```

- **Mistakes in `cqlinput` are reported together**, as `>>> INPUT ERROR`, before the run stops. Those for RF and beams can come in a second run, since this input is read later.
- **Warnings** have the form `WARNING from routine: text`, and are listed again before `>>> END OF CQL3D PROGRAM <<<`. Look at this list: some options are reset, or have no effect.
- **After an error the `.nc` file has all time steps before it.**

Runs that got through before, and stop now:

| Case | Before |
|---|---|
| A restart file that is missing, has no `f`, or cannot be read | Went on with a wrong distribution function |
| Another input file (`eqdsk`, rays, `difus_io_file`) without a variable that is needed | Went on with undefined values |
| Density that is NaN | Went on to the end |
| Neutral beams without any beam current in the plasma | Division by zero |
| Neutral beams with an unknown `ashape`, `naptr` above 10, or `multiply` without `multiplyn` | Went on, or stopped later without a reason |
| `eqsource="miller"`, no convergence for a point | Waited for a key (`pause`) |

## Input that has to be changed

**Convert old files first.** On 2026-12-29, 145 of the 696 namelist variables were removed (c[439], c[444], c[452]-c[454], c[457]). A run with an old file stops, and lists those that are in it. This converts a file, and says what it did. The results stay the same, except for beams:

```bash
python3 python/update_cqlinput.py cqlinput cqlinput_new
```

| Removed | Now |
|---|---|
| `lh`, `ech`, `fw` | `rftype(k)="lh"`, `"ec"`, `"fw"` for each file with rays, also for text files (`rfread="text"`). Without `rffile`, the names are `raylh`, `rayech`, `rayfw`, with `.nc` for netCDF |
| `lrzdiff`, `lsdiff` | `lrzmax > lrz` or `lsmax > ls` is enough. This solves for `f` on some of the surfaces only; with `lrzmax` it stopped before (c[440]) |
| `rzset` | `rya` is used if it is given. Before, it was ignored without `rzset="enabled"` |
| `scatmod` | `scatfrac` is always used. Default 1 |
| `pellet`, `pellet_tstart` | `imp_depos_method="pellet"`, `tstart_imp` |
| `asor`, `scm2`, `sellm1`, `sellm2`, `sem1`, `sem2`, `seppm1`, `seppm2`, `sthm1`, `szm1`, `szm2` | `asorz`, `scm2z`, ... with a z at the end. Those without it had no effect |
| `machine`, `fow`, `yreset`, `ylower`, `yupper`, `numby`, `eseswtch`, `precond`, `lmidpln`, `eqmodel`, `fpsimodl`, `model_dens_nD0`, `f3d_format`, `manymat`, `nlwritf` | Nothing. Only one value worked, or they changed nothing |
| `call_lh`, `call_ech`, `call_fw`, `ieqbrurf`, `nrfstep1`, `nrfstep2` | Nothing. They were for ray tracing codes that CQL3D does not start any more |
| `rmirror`, `gsla`, `gslb`, `zmax` | Nothing. They belonged to `machine="mirror"`, which stopped. CQL3D-m has mirrors |
| `iexcit`, `ne_tk`, `ds_tk`, `fe_tk` | Nothing. There is one model of the beam stopping, without data files: fits of Janev, with a factor for ionization in steps. It is within about 10% of ADAS, see [formulation.md](formulation.md) |
| `read_birth_pts`, `birth_pts_files`, `nbirth_pts_files`, `nbirth_pts` | Nothing. Birth points from NUBEAM cannot be read any more |
| `bsign` | Nothing. The sign of Btor is taken from the eqdsk file (c[454]). A value other than 1 or -1 multiplied a negative field without a message: `bsign=-2.` doubled it |
| `partner`, `eqdskalt`, `kpress`, `read_data_filenames` | Nothing. `partner` and `kpress` changed no result, `eqdskalt` wrote an eqdsk file with q=0, and the names of NIMROD files come from `read_data_filenames_prefix` and `_suffix` (c[453]) |
| `iborb`, `inubpat`, `npat`, `npskip` | Nothing. They did not work, or were set back to their defaults |
| 80 others, for example `plt3d`, `timbplt`, `veclnth`, `iuser`, `epar`, `eper` | Nothing. They were not used. The list is in `src/error_m.f90` |

Converted files do not work in CQL3D-m or the original code. Files made with `cql3dui` of CompX have to be converted.

Other changes:

| Input | Now |
|---|---|
| `noplots` and `netcdfnm` both not set | Stops. Set `netcdfnm="enabled"`, or `noplots="enabled1"` for no plots (c[426]) |
| `soln_method="itsol1"`, or a value that does not exist | Stops. Use `"itsol"` (c[424]) |
| Two `&setup` sections, or `&fsetup` | The first one must be called `&setup0` (c[384]) |
| `nlrestrt="enabled"` (restart from a text file) | Stops. Use `"ncdfdist"` or `"ncregrid"`, which read the .nc file (c[384]) |
| Restart with `cqlpmod="enabled"` | Not available (c[384]) |
| `lossmode="frm_file"`, `lossfile` (losses from a file) | Removed: it has never worked. Such an input stops with a message (c[452]) |
| `partner="lsc"` (rays from LSC) | Removed, now with `partner` itself (c[452], c[453]). Their n_parallel has the other sign, so do not use such files |
| `iprone`, `iprote`, `iproti="asdex"` | Removed, with `acoefne` and `acoefte`. Such an input stops with a message: use `"parabola"` or `"spline"` (c[457]) |
| `eqsource="topeol"`, `"tsc"` | Removed: `"tsc"` could not work since 2007, `"topeol"` was in no test. Such an input stops with a message (c[453]) |
| Eqdsk file with `F=R*B_phi` and `btor` of different sign | Runs, with the sign of `btor` for both, and a warning. It stopped with a message about psi=NaN (c[451]) |
| `pinch` with an unknown value | Stops (c[421]) |
| `adimeth="enabled"` together with `it3dv` or `it3drv` | Stops (c[395]) |

`colmodl=3` no longer needs a Maxwellian copy of each general species in the input: a missing one is added (c[372]).

## New options

| | |
|---|---|
| `OMP_NUM_THREADS` (environment) | Threads, which need much less memory than MPI ranks. See `README.md` |
| `python/cql3d_pre.py`, `cql3d_post.py` | Show in the terminal what an input will give, and the results of a run (c[441]) |
| `lu_method` | Solver for `soln_method="direct"`: `"grid"` (fast, default with MPI) or `"lapack"` (default in the serial version) |
| `gmres_tol` | Accuracy of the iterative solvers |
| `it3dv`, `it3drv` | Now work with several general species, also with a pinch |
| `f_bc_out` | Boundary condition of radial transport at the edge |
| `rdcfile` | Can be binary, which is read twice as fast: [rdc_binary_format.md](rdc_binary_format.md) |
| `<mnemonic>_timing.csv` | Written by every run: time and memory of each part of the code |

The variables are described in `cqlinput_help`.

## Files and building

The source is in `src`, executables are in `exec`, documents in `docs`, scripts in `python`. There is one Makefile: `make -j8 cql3d`, with `BUILD=serial` for the serial version. The executables are now `exec/xcql3d_mpi` and `exec/xcql3d_serial`. See `README.md`.
