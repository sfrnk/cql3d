# Plots and their data

The code writes data, and `plot_cql3d.py` makes the plots. Everything is in the main output file, `<mnemonic>.nc`. Until 2026-12-28 the code made the plots itself, with PGPLOT, in `<mnemonic>.ps`.

```bash
python3 python/plot_cql3d.py RUN.nc                      # all plots: RUN.pdf
python3 python/plot_cql3d.py RUN.nc --pages density,contours --surfaces 1,10 --steps last
python3 python/plot_cql3d.py RUN.nc --axis energy --xmax 80
python3 python/plot_cql3d.py -h                          # all pages and options
```

It needs numpy, scipy and matplotlib. It also reads the RF files next to `RUN.nc`, `RUN_krfNNN.nc` (rays, diffusion coefficients) and `RUN_rdc.N.nc`. Pages without data are left out, so files of older versions can be plotted too, with fewer pages.

## Order of the pages

As in the `.ps` files of PGPLOT. The names are those for `--pages`; the order is always this one.

1. **Start, n=0:** `spectra`, `beam`, the profiles `density` and `energy`, `geometry` (flux surfaces, rays).
2. **Each time step** of `nplot` and `nplt3d`, and the last one:
   - **Each flux surface:** `local` (the page LOCAL RADIAL QUANTITIES), `diffusion`, `traces`, `source`, `powers`, `cuts`, `fluxcuts`, `losses`, `fpar`, `orbit`, `contours`, `flux`. A page has the plots of one or two of the old routines, for all general species or for one after the other.
   - **Then the radial profiles:** `density`, `energy`, `field_line` (CQLP), `current`, `fusion`, `power`, `conservation`.
3. **End:** `runaway`, for each surface.

Different from the old order: RF diffusion coefficients are with their surface. They came before the first surface.

Species are labelled general, Maxwellian or impurity (Z > 2). `power` gives the total absorbed power, for each source and species. "From the ray data" is the power that the rays lose (`urfmod`); with `rdcfile` there is none, and the RF power is that of the solution for `f`.

## What to set in `cqlinput`

| Input | Effect |
|---|---|
| `netcdfnm="enabled"` | Needed. A run with plots but without netCDF output stops with a message |
| `noplots="enabled1"` | No data for plots. The file then has only its other content |
| `netcdfshort="lngshrtf"`, `nsave=...` | Steps for which the file has `f`. By default it has only the last step. Include the last step in `nsave` |
| `nplot` | Steps for the data of single surfaces, below. The last step is always added |
| `nplt3d` | Steps for the radial profiles. n=0 and the last step are always added |
| `nrskip` or `irzplt` | Surfaces for which these data are written |

The run prints a warning if `nplot` has steps for which `f` is not saved. The switches `plt*` choose the large arrays. All are described in `cqlinput_help`, section PLOT.

X-ray spectra and fusion power of the distributions are in the main variables `eflux` (first and last step, or all with `softxry="ncdf_all"`) and `fuspwrv`, `fuspwrvt` (last step). For the steps `nplt3d` in between there are `plt_` variables, since c[450]. **Only at the last step:** `f`, the current and RF power against u (all steps with `netcdfshort="long_jp"`), and RF diffusion coefficients (`"longer_b"`).

## Variables

Names start with `plt_`. They are not in the file twice: what the file has under another name is not repeated. Reals have 4 bytes. The order of the dimensions is that of Fortran; Python has it the other way round.

| Dimension | Meaning |
|---|---|
| `pitch`, `u` | as in `f`: meshes `y` and `x` |
| `psurf` | surfaces plotted; `plt_psurf` has their index in `f` (from 1) |
| `plot` | time steps `plt_plot_n` |
| `prof` | time steps `plt_prof_n` |
| `hist` | all steps, as `time` |
| `gen`, `species` | general species, all species |
| `surf`, `rho` | surfaces with a solution (as `f`), all surfaces (`rya`) |

Missing values, for instance steps that the run did not reach, have the netCDF fill value 9.97e36.

### Velocity space, for single surfaces

| Variable | Dimensions | Content | Switched on by |
|---|---|---|---|
| `df` | pitch u psurf gen plot | Change of `f` in the step, transport included | `pltd="df"` |
| `source` | pitch u psurf gen (plot) | Particle source, bounce-averaged | `pltso` (default), if `nso>0`; `"first"` once |
| `d_rr` | pitch u psurf gen (plot) | Radial diffusion coefficient, cm2/s | `transp`, `pltdrr` (default `"first"`: once) |
| `gone` | pitch u psurf gen | Loss region: -1 lost in one transit, 0 confined | `pltlos`, if there are losses |
| `gflux_K` | pitch u psurf gen plot | -x² times the flux in x, at (i, j+1/2) | `pltflux`, `pltvecal`, `pltstrm` |
| `hflux_K` | pitch u psurf gen plot | -x sin(theta) times the flux in theta, at (i+1/2, j) | same |
| `vflux` | u psurf gen plot | Net flux in u, (tau_ei/n) dn/dt | always |
| `fpar` | upar psurf gen plot | Distribution in u_par, mesh `xl` (see below) | `pltprpp`, `ngen>1` |
| `densz` | pol erange psurf gen plot | Density along the orbit for ranges of energy | `pltdn`, `negyrg>0` |
| `eegy`, `jegy` | erange 2 psurf gen | Limits of these ranges, in keV and as index of `u` | same |
| `urfb`, `urfb_mode` | pitch u psurf umode | RF diffusion coefficient of the modes that are not in the `_krf` files; their mode numbers | `plturfb` (default) |
| `vlfb` | pitch u psurf mode | The same for the models `vlfmod` and `vlhmod` | always |
| `mode_species` | mode | General species of each mode | with these |
| `rdc_species` | rdc | General species of the RF coefficients in `RUN_rdc.N.nc` | `rdcmod` |

K is `total`, `coll`, `efld`, `rf`, `sync` or `rad` (bremsstrahlung and other energy losses). A 5-dimensional array takes 4·iy·jx bytes for each surface, species and step: 0.7 MB for 300 x 600.

### Profiles and time traces

| Variable | Dimensions | Content |
|---|---|---|
| `dens_fsa` | gen rho prof | Density, average over the flux surface, cm-3 |
| `dens_nl` | gen surf prof | Midplane density without the loss region |
| `currv_` | gen rho prof | Current density after the velocity step, before transport, A/cm2 (only with `transp`) |
| `currtpz` | rho prof | Current of the general ions with electron screening, A/cm2 (only without general electrons) |
| `sorpw_nbi` | gen rho prof | Power of beam or knock-on source, W/cm3 (only with one of them) |
| `fuspwrm` | reaction surf prof | Fusion power with Maxwellians, W/cm3 (only with `sigmamod`) |
| `fuspwrv`, `fuspwrvt` | reaction surf prof; reaction prof | Fusion power of the distributions, W/cm3, and its volume integral, W. Only for steps before the last one, else a fill value: that is in `fuspwrv`, `fuspwrvt` |
| `eflux` | sxr_en sxr_view prof | X-ray spectra, ergs/cm2/s/ster/eV, at the energies `en_`. Only for steps between the first and the last one, else a fill value: these are in `eflux`. Not with `softxry="ncdf_all"` |
| `power_dfdt` | hist gen surf | Power density from df/dt |
| `rovsp` | hist surf | Resistivity/Spitzer |

### Geometry, beam, sight lines

| Variable | Dimensions | Content |
|---|---|---|
| `solr`, `solz`, `lorbit` | orbit rho | Flux surfaces, cm; number of points of each |
| `rcontr`, `zcontr` | lcfs | Last closed surface |
| `rlimiter`, `zlimiter` | limiter | Limiter |
| `birth` | birth birthc gen prof | Some birth points of the beam: x, y, z, R (cm), vx, vy, vz (cm/s). R is that of the birth, x and y may be shifted by the gyroradius. Number: `nfrplt` |
| `sxr_r`, `sxr_z`, `npa_r`, `npa_z` | chord view | Sight lines of the X-ray and neutral particle diagnostics |
| `input` | characters | Text of `cqlinput`, as a record; not plotted (`pltinput`) |

### CQLP

`lsindx`, `solrs`, `solzs`: positions along the field line. `vth`: thermal velocity. `powers_t` (terms as in `powers`), `dens_t`, `energy_t`, `curr_t`, `consn_t`: time traces for each position, where the main variables have only one surface. `denpar`, `enrgypa`: density and energy along the field line.

## Notes

- **`xl` was shifted by one point** relative to `fl` and `plt_fpar` in files of versions before `cql3d_turbo_261229.4` (c[449]): there, value i of `fl` belongs to `xl[i+1]`. The script recognizes these files and corrects them.
- With `tavg` on, `f` is the average over time. The script says so.
- `pltflux`: the old plots showed `f` instead of the flux for the five pitch angles. The new ones show the flux.
- **To add data:** define the variable in `pltf_def` (`pltfile.f90`) and write it with `put` in `pltf_surf` (single surfaces), `pltf_prof` (profiles), `pltf_hist` (time) or `pltf_init` (once). **To add a page:** see the text at the top of `plot_cql3d.py`.
