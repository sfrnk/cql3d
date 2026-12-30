# CQL3D Turbo

```text
⠀⠀⠀⠀⣠⣴⣶⣶⣶⣶⣦⣄⣀⣴⣶⣶⠀⠀⠀⢀⣠⣴⣶⣾⣿⣿⣷⣶⣤⡀⠀⠀⠀⠀⣶⣶⣶⣶⣶⣶⣶⠆⠀⠀⠀⠀⠀⠀⠀⢀⣠⣤⣶⣶⣶⣶⣶⣶⣤⣄⡀⠀⠀⠀⠀⣶⣶⣶⣶⣶⣶⣶⣶⣶⣶⣤⣄⡀
⠀⠀⣰⣿⣿⣿⣿⣿⡿⠛⠻⣿⣿⣿⣿⡟⠀⢠⣶⣿⣿⣿⣿⠋⠉⢹⣿⣿⣿⣿⣆⠀⠀⠀⣽⣿⣿⣿⣿⣿⠁⠀⠀⠀⠀⠀⠀⠀⣰⣿⣿⣿⣿⣿⠉⠙⢿⣿⣿⣿⣿⣦⡀⠀⠀⣽⣿⣿⣿⣿⡿⠉⠙⢿⣿⣿⣿⣿⣆
⠀⣼⣿⣿⣿⣿⣿⠏⠀⠀⠀⠘⣿⣿⡿⠀⣰⣿⣿⣿⣿⣿⠃⠀⠀⣸⣿⣿⣿⣿⣿⠀⠀⢠⣿⣿⣿⣿⣿⠇⠀⠀⠀⠀⠀⠀⠀⠀⠹⢿⣿⣿⡿⠟⠀⠀⣸⣿⣿⣿⣿⣿⡇⠀⢰⣿⣿⣿⣿⣿⠇⠀⠀⢸⣿⣿⣿⣿⣿
⢸⣿⣿⣿⣿⣿⡏⠀⠀⠀⠀⠀⠈⠉⠁⢰⣿⣿⣿⣿⣿⡇⠀⠀⢀⣿⣿⣿⣿⣿⡿⠀⠀⣾⣿⣿⣿⣿⡿⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢀⣤⣤⣾⣿⣿⣿⣿⡿⠟⠀⠀⣾⣿⣿⣿⣿⡿⠀⠀⠀⣿⣿⣿⣿⣿⣿
⣿⣿⣿⣿⣿⣿⠁⠀⠀⠀⠀⠀⠀⠀⠀⣿⣿⣿⣿⣿⡿⠀⠀⠀⣸⣿⣿⣿⣿⣿⠃⠀⢰⣿⣿⣿⣿⣿⠃⠀⠀⠀⠀⣀⠀⠀⠀⣀⣀⣀⣀⠀⠘⠛⠻⣿⣿⣿⣿⣧⣄⠀⠀⢰⣿⣿⣿⣿⣿⠃⠀⠀⢸⣿⣿⣿⣿⣿⠇
⢻⣿⣿⣿⣿⣿⠀⠀⠀⠀⣠⣾⣶⠀⠀⣿⣿⣿⣿⣿⡇⠀⠀⢠⣿⣿⣿⣿⣿⠋⠀⠀⣿⣿⣿⣿⣿⡟⠀⠀⢀⣴⣿⣿⡇⠀⣾⣿⣿⣿⣿⣷⠀⠀⠀⣿⣿⣿⣿⣿⣿⠀⠀⣿⣿⣿⣿⣿⡟⠀⠀⢠⣿⣿⣿⣿⣿⡟
⠈⢻⣿⣿⣿⣿⣶⣤⣴⣾⣿⡿⠋⠀⠀⠹⣿⣿⣿⣿⣇⣀⣠⣿⣿⣿⣿⠟⠁⠀⠀⣸⣿⣿⣿⣿⣿⣁⣀⣤⣿⣿⣿⣿⠁⠀⢿⣿⣿⣿⣿⣯⣀⣠⣴⣿⣿⣿⣿⣿⠟⠀⣸⣿⣿⣿⣿⣿⣁⣠⣴⣿⣿⣿⣿⡿⠋
⠀⠀⠈⠛⠿⠿⠿⠿⠿⠛⠋⠀⠀⠀⠀⠀⠈⠛⠿⠿⣿⣿⣿⡿⠛⠋⢁⣄⠀⠀⠾⠿⠿⠿⠿⠿⠿⠿⠿⠿⠿⠿⠿⠃⠀⠀⠀⠉⠛⠻⠿⠿⠿⠿⠿⠿⠟⠛⠋⠀⠀⠿⠿⠿⠿⠿⠿⠿⠿⠿⠿⠟⠛⠋⠁
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠸⣿⣿⣿⣿⣿⣿⣿⠀⠀⠀⠀⠀⠀⠀⠀⠀⢀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠹⣿⣿⣿⣿⣿⠏⠀⠀⠀⠀⠀⠀⠀⠀⣰⡿⠁⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⣰⡿⠁
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠉⠉⠉⠀⠀⠀⠀⠀⣀⣀⣀⣀⣰⣿⣁⣀⣀⡀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⣰⡿⠁
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠈⠛⠛⠛⣻⡟⠛⠛⠛⠛⢋⣾⡷⠀⠀⠀⠀⢠⣾⠂⠀⣴⣷⡿⠿⠿⠿⣷⡀⣰⣿⡵⠾⠿⠿⠿⢿⣷⡀⠀⣠⣴⣿⠿⠿⠿⢿⣷⡀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⣼⡟⠀⠀⠀⠀⢀⣾⡿⠁⠀⠀⠀⢠⣿⠃⠀⣿⡟⠉⠀⠀⠀⠀⠈⣰⡿⠁⠀⠀⠀⠀⠀⢨⡿⠁⢠⡿⠋⠀⠀⠀⠀⢨⡿⠁
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⣼⡟⠀⠀⠀⠀⢠⣿⡟⠀⠀⠀⠀⣰⡿⠁⢀⣾⠏⠀⠀⠀⠀⠀⠀⣰⡿⠁⠀⠀⠀⠀⠀⣠⡿⠁⢠⡿⠁⠀⠀⠀⠀⣠⡿⠁
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢸⣿⣤⣤⣤⣄⠀⢿⣿⣤⣤⣤⣤⣾⣿⣿⣄⣾⠏⠀⠀⠀⠀⠀⠀⣰⣿⣷⣤⣤⣤⣤⣴⣿⠟⠃⠀⢻⣧⣤⣤⣤⣴⣿⣿⣧⣤⡀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠉⠉⠉⠉⠁⠀⠀⠉⠉⠉⠉⠉⠉⠉⠉⠁⠁⠀⠀⠀⠀⠀⠀⠀⠈⠀⠉⠉⠉⠉⠉⠉⠀⠀⠀⠀⠀⠉⠉⠉⠉⠉⠉⠉⠉⠉
```

CQL3D Turbo solves the bounce-averaged Fokker-Planck equation for several species in toroidal plasmas, with collisions,
RF heating and current drive, neutral beams, a DC electric field and radial transport: two dimensions in velocity and one in
radius. It continues CQL3D by R.W. Harvey and Yu.V. Petrov ([CompX](http://www.compxco.com/cql3d.html)), with corrected
errors, new solvers, and one build for everything. "CQL3D" in the guides means this version. An ITER case with
300 x 600 x 60 points took 224 s on 3 cores, and now takes 4 to 5 s on 10.

**If you used an earlier version:** some results are different now, and old input files must be converted, with one command.
See [docs/changes_since_251215.md](docs/changes_since_251215.md).

| Folder | Contents |
|---|---|
| `src` | Source code, Fortran 90 |
| `make` | Settings for each compiler and machine; batch scripts for Perlmutter |
| `exec` | Executables, after a build |
| `python` | Programs to check inputs, to plot results, and to convert old files. Tools for developers are in `python/dev` |
| `examples` | Two complete runs, with comments |
| `00_Cql3d_Regression_Tests` | Test cases and reference results |
| `docs` | Guides, papers and the change log |
| `archived_docs` | Notes of the original authors, partly out of date |
| `ADPAK_data` | Atomic data for impurity radiation, read by some cases |

| Guide | Contents |
|---|---|
| [docs/cqlinput_help](docs/cqlinput_help) | All input variables |
| [examples/README.md](examples/README.md) | The examples, and how to start from them |
| [docs/changes_since_251215.md](docs/changes_since_251215.md) | Results and inputs that changed since the version of CompX |
| [docs/perlmutter.md](docs/perlmutter.md) | Best settings on Perlmutter (NERSC): build, ranks, threads, batch script |
| [docs/plot_data.md](docs/plot_data.md) | What the `.nc` file has for plots |
| [docs/rdc_binary_format.md](docs/rdc_binary_format.md) | Files with RF coefficients from TORIC or AORSA |
| [docs/cql3d_manual.pdf](docs/cql3d_manual.pdf), `docs/papers` | Physics. Short overview: `archived_docs/README_cql3d_overview` |
| [docs/README.md](docs/README.md) | Reports for developers: open points, performance, tests |
| `CLAUDE.md` | Code structure and rules for changes |

## Installing on Ubuntu or WSL

Tested on Ubuntu 22.04 and 24.04. On Windows, install WSL first by running `wsl --install -d Ubuntu-24.04` in a PowerShell
opened as administrator. All that follows is typed in Ubuntu.

**1. Install the packages**

```bash
sudo apt update
sudo apt install build-essential gfortran git python3 python3-numpy python3-scipy \
    python3-matplotlib python3-pip libopenmpi-dev openmpi-bin libnetcdf-dev libnetcdff-dev \
    libopenblas-dev
python3 -m pip install --user 'plotext>=5.3,<6'      # Ubuntu 24.04: add --break-system-packages
```

| Packages | Used for |
|---|---|
| `build-essential`, `gfortran`, `git`, `python3` | All builds (`make` calls a Python script) |
| `libnetcdf-dev`, `libnetcdff-dev` | All builds: output files |
| `libopenmpi-dev`, `openmpi-bin`, `libopenblas-dev` | MPI version |
| `python3-numpy`, `python3-scipy`, `python3-matplotlib` | Checking the test results, plots |
| `plotext` | Plots in the terminal |

PGPLOT and X11 are not needed any more.

**2. Get the code and build it.** On WSL, keep it in your home directory, not under `/mnt/c`, which is slow.

```bash
git clone https://github.com/sfrnk/cql3d_turbo.git
cd cql3d_turbo
make -j8 cql3d                      # MPI and threads: exec/xcql3d_mpi
```

**3. Test it**, in about a minute. The last line must be `PASSED`.

```bash
make test
```

## Building

```bash
make                                # lists all builds and options
make -j8 cql3d                      # exec/xcql3d_mpi, the fastest one, also on a single computer
make -j8 cql3d BUILD=serial         # exec/xcql3d_serial, one process; gives the reference results
make -j8 cql3d DEBUG=1              # exec/xcql3d_mpi_debug, with bounds checks
make clean                          # removes one build; make cleanall removes all
```

| `BUILD=` | |
|---|---|
| `mpi` (default) | MPI and threads, gfortran and Open MPI |
| `serial` | gfortran, no MPI, no threads |
| `intel` | MPI and threads, Intel ifx and Intel MPI |
| `perlmutter-gnu`, `perlmutter-intel` | Perlmutter (NERSC). Modules are listed in `make/<BUILD>.mk`, batch scripts are in `make/perlmutter` |

`intel` and `perlmutter-intel` have not been tried since the conversion to Fortran 90 and threads in December 2026. `perlmutter-gnu` passes all tests; for its build and the best settings see [docs/perlmutter.md](docs/perlmutter.md).
Processors from AMD need nothing special.

## Running

```bash
cd my_run                                                   # has cqlinput and the files that it names
python3 ~/cql3d_turbo/python/cql3d_pre.py                   # look at the input first
export OMP_NUM_THREADS=10
mpirun.openmpi -np 1 --bind-to none ~/cql3d_turbo/exec/xcql3d_mpi
python3 ~/cql3d_turbo/python/cql3d_post.py <mnemonic>.nc    # and at the results
```

The program takes no arguments. It reads `cqlinput`, and the files named in it, from the current directory, and writes the
results to `<mnemonic>.nc` there. Some cases also need a link to `ADPAK_data` in that directory.

**Ranks and threads.** Use one MPI rank per computer or processor, and as many threads as it has cores: threads need much less
memory than ranks. Without `OMP_NUM_THREADS` there is one thread. More ranks x threads than flux surfaces do not help. To find
the fastest layout for a machine and grid, with nothing else running:

```bash
python3 python/dev/layout_scan.py --exe exec/xcql3d_mpi --grid 300x600x60      # pitch angles x momenta x surfaces
```

For Perlmutter this is done: see [docs/perlmutter.md](docs/perlmutter.md).

**Errors and warnings.** A complete run ends with `>>> END OF CQL3D PROGRAM <<<` and exit status 0. Above it is a list of all
warnings, which says, for example, which input was reset. A run that fails prints `>>> ERROR in ...` with the reason, and ends
with exit status 1. Mistakes in `cqlinput` are reported together, as `>>> INPUT ERROR`. The `.nc` file then has the time steps
before the error.

**Input files of older versions** stop with a list of variables that no longer exist. This converts them, and the results stay
the same:

```bash
python3 python/update_cqlinput.py cqlinput cqlinput_new
```

**RF coefficients** from TORIC or AORSA (`rdcfile`) can be text or binary. Binary files are read about twice as fast:
see [docs/rdc_binary_format.md](docs/rdc_binary_format.md).

## Looking at inputs and results

| Program | Shows |
|---|---|
| `python/cql3d_pre.py` | In the terminal, **before a run**: species, meshes, flux surfaces with rays and resonances, q, density and temperature profiles, resolution of the momentum mesh, missing files and mistakes |
| `python/cql3d_post.py` | In the terminal, **after a run**: summary with power balance, profiles, history, power deposition, current, contour lines and cuts of the distribution function |
| `python/plot_cql3d.py` | All plots in one PDF |

```bash
python3 python/cql3d_pre.py equil my_run/cqlinput --harmonics 5
python3 python/cql3d_post.py contours RUN.nc --species 1 --rho 0.3 --axis energy
python3 python/cql3d_post.py profiles RUN.nc --species 1 --time 0,0.05       # density and energy at two times
python3 python/cql3d_post.py history RUN.nc --rho 0.1,0.5                    # and against time on two surfaces
python3 python/cql3d_post.py power RUN.nc --integrated
python3 python/plot_cql3d.py RUN.nc                                          # RUN.pdf
```

Each has `-h` for all options. For the PDF, the run needs `netcdfnm="enabled"` in `cqlinput`. The variables `plt*` choose what is
written for plots, and `nplot` and `nplt3d` at which time steps. By default the file has the distribution function for the last
step only; for others set `netcdfshort="lngshrtf"` and `nsave`.

## Testing

`make test` runs the regression tests with 2 ranks x 4 threads and compares all variables in the `.nc` files with the
reference results. For another build, or fewer cores: `make test BUILD=serial`, `make test NP=1 THREADS=2`. If a case fails, look
at its output in the directory that is printed, for example `test5/log`. The cases are described in
`00_Cql3d_Regression_Tests/README_cql3d_tests`.

After a change of the code, `make check` also has to end without an error. It takes about 2 minutes with 20 cores, and runs
the checks of the source and all tests with a known result, for example:

```bash
python3 python/dev/diffusion_test.py --exe exec/xcql3d_mpi        # radial transport
python3 python/dev/tolerance_test.py --exe exec/xcql3d_mpi        # accuracy of the iterative solver
python3 python/dev/error_test.py --exe exec/xcql3d_mpi --np 2     # runs that must fail
```

Options that no test covers are run by `python/dev/trial_runs.py`. Most of them have no reference results, but it shows what a
change alters. Run it before and after the change:

```bash
python3 python/dev/trial_runs.py --exe exec/xcql3d_mpi --np 1 --threads 2 --jobs 4 --out ~/trial_before
# change the code and build it again
python3 python/dev/trial_runs.py --exe exec/xcql3d_mpi --np 1 --threads 2 --jobs 4 --out ~/trial_after --against ~/trial_before
```

The runs `beam` and `iters` need files that are not in the repository, and are skipped without them.

## Versions

| Tag | |
|---|---|
| `compx-251215.2` | Last version by Bob Harvey and Yuri Petrov, February 2026 |
| `pre-f90` | Last version in fixed-form Fortran 77, December 2026: errors corrected, but before the conversion to Fortran 90 modules, threads and the new solver |

`git checkout pre-f90` gives the old files, with the makefiles and instructions of that time. All changes since are in
[docs/a_change.h](docs/a_change.h).

## License

CQL3D was written by R.W. Harvey and Yu.V. Petrov, CompX, Del Mar, California, and developed from CQL by G.D. Kerbel and
M.G. McCoy. It is free software under the GNU General Public License, version 3 or later; the copyright notice is at the beginning of
`src/a_cqlp.f90`. CQL3D Turbo is a modified version under the same license. Please cite the original code:
R.W. Harvey and M.G. McCoy, "The CQL3D Fokker-Planck Code", Proc. IAEA TCM on Advances in Simulation and Modeling of
Thermonuclear Plasmas, Montreal, 1992, p. 489-526, IAEA, Vienna (1993).
