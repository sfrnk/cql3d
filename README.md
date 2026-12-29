# cql3d

Bounce-averaged, multi-species, collisional/RF-quasilinear Fokker-Planck code for toroidal plasmas. Inputs are described in `cqlinput_help`, the physics in `README_cql3d_overview` and at http://www.compxco.com/cql3d.html.

**If you used an earlier version** (git_cql3d_251215.2 or before): the code is now much faster (an ITER case took 224 s on 3 cores, and takes 4 to 5 s on 10), and errors were corrected that change results, among them for radial transport, neutral beams, Ampere-Faraday and knock-on electrons. Some old input files need small changes. See [doc/changes_since_251215.md](doc/changes_since_251215.md).

What is still open, for users and developers: [audit/handoff.md](audit/handoff.md).

## Install on Ubuntu or WSL

Tested on Ubuntu 22.04 and 24.04. For WSL, first install Ubuntu from a Windows PowerShell opened as administrator, restart if asked, and open Ubuntu from the start menu. All that follows is typed in Ubuntu.

```powershell
wsl --install -d Ubuntu-24.04
```

**1. Packages.** These must be installed before building:

```bash
sudo apt update
sudo apt install build-essential gfortran git python3 python3-numpy python3-scipy \
    python3-matplotlib libopenmpi-dev openmpi-bin libnetcdf-dev libnetcdff-dev \
    libopenblas-dev
```

| Packages | Needed for |
|---|---|
| `build-essential`, `gfortran`, `git`, `python3` | all builds (`make` calls a Python script) |
| `libnetcdf-dev`, `libnetcdff-dev` | all builds: output files |
| `libopenmpi-dev`, `openmpi-bin`, `libopenblas-dev` | MPI version |
| `python3-numpy`, `python3-scipy` | checking the test results, plots |
| `python3-matplotlib` | plots |

PGPLOT and X11 are not needed any more, nor is the variable `PGPLOT_DIR`.

**2. Get the code and build it.** On WSL, keep it in the Linux file system (your home directory), not under `/mnt/c`, which is slow.

```bash
git clone https://github.com/sfrnk/cql3d.git
cd cql3d
make -j8 -f makefile_mpi.wsl_gfortran      # MPI and threads: xcql3d_mpi.wsl_gfortran
make -j8 -f makefile_gfortran64.Ubuntu     # serial: xcql3d_gfortran64
```

One of the two is enough; the MPI version is the faster one, also on a single computer. Then run the tests, see [below](#test).

**AMD processors** need nothing special. `BLAS=aocl` takes AMD's own BLAS and LAPACK, compiled by `./build_aocl.sh`, instead of OpenBLAS, but with the present solver a run takes the same time with both (measured on a Ryzen 9 5950X).

## Makefiles

Run `make -j8 -f` with one of these. Packages and modules are listed at the top of each file.

| Makefile | Build |
|---|---|
| `makefile_gfortran64.Ubuntu` | serial, gfortran |
| `makefile_mpi.wsl_gfortran` | MPI, WSL2/Ubuntu, gfortran and OpenMPI |
| `makefile_mpi.wsl_intel` | MPI, WSL2/Ubuntu, Intel ifx and Intel MPI |
| `makefile_mpi_gnu.perl`, `makefile_mpi_intel.perl` | MPI, Perlmutter (NERSC); batch scripts in `perlmutter/` |

All of them include `makefile_common`, which has the source list, the rules and the options (`DEBUG=1`, `BLAS=`, `OPENMP=`). Add a new source file there.

The Intel and Perlmutter makefiles have not been tried since the conversion to Fortran 90 modules and threads (2026-12-28).

Makefiles for other machines were removed on 2026-12-27; the last commit that has them is 599bf14.

## Run

The MPI version also has OpenMP threads, which need much less memory than ranks. Use one rank per machine or processor, and as many threads as it has cores:

```bash
export OMP_NUM_THREADS=10
mpirun.openmpi -np 1 --bind-to none ./xcql3d_mpi.wsl_gfortran
```

Without `OMP_NUM_THREADS` there is one thread per rank. The serial version is run as `./xcql3d_gfortran64`.

Ranks and threads beyond the number of flux surfaces have nothing to do. Which layout is the fastest depends on the machine and the grid. To measure it, with nothing else running:

```bash
python3 audit/layout_scan.py --exe ./xcql3d_mpi.wsl_gfortran --grid 300x600x60      # iy x jx x lrz of your runs
```

The program takes no arguments. It reads `cqlinput`, and the files named in it, from the current directory, and writes the results to `<mnemonic>.nc` there. Some cases also need links to `adas_dir` and `ADPAK_data` in that directory.

**Errors and warnings.** A complete run ends with `>>> END OF CQL3D PROGRAM <<<` and exit status 0. Above it is a list of all warnings of the run, which says, for example, which input was reset. A run that fails prints `>>> ERROR in ...` with the reason, and ends with exit status 1. Mistakes in `cqlinput` are reported together, as `>>> INPUT ERROR`. The `.nc` file then has the time steps before the error.

Files of RF diffusion coefficients from TORIC or AORSA (`rdcfile`) can be text or binary. Binary files are read about twice as fast: see [doc/rdc_binary_format.md](doc/rdc_binary_format.md).

**Examples:** [examples/](examples/README.md) has two complete cases, ray tracing in DIII-D and ITER with RF coefficients from a full-wave code. Each has a `cqlinput` with comments and a `run.sh` that runs it and makes all plots.

## Plots

`plot_cql3d.py` makes all plots of a run from its `.nc` file, in one PDF:

```bash
python3 plot_cql3d.py <mnemonic>.nc                                    # all plots: <mnemonic>.pdf
python3 plot_cql3d.py <mnemonic>.nc --pages density,current,contours --surfaces 1,10 --steps last
python3 plot_cql3d.py -h                                               # all options and pages
```

The run needs `netcdfnm="enabled"` in `cqlinput`. The variables `plt*` choose what is written for plots, `nplot` and `nplt3d` at which time steps, and `noplots="enabled1"` leaves it out. By default the file has the distribution function `f` for the last step only; for other steps set `netcdfshort="lngshrtf"` and `nsave`. See [doc/plot_data.md](doc/plot_data.md).

## Test

From the main directory, run all test cases and compare them with the reference results. This takes about a minute:

```bash
python3 audit/run_cases.py --exe ./xcql3d_mpi.wsl_gfortran --np 2 --threads 2 --out ~/cql3d_tests
python3 00_Cql3d_Regression_Tests/check_results.py ~/cql3d_tests
```

The first command prints `ok` or `FAIL` for each case: whether it ran to the end. The second compares all variables in the `.nc` files, and its last line must be `PASSED`. If a case fails, look at its output, for example `~/cql3d_tests/test5/log`.

- **Serial version:** `--exe ./xcql3d_gfortran64`, without `--np` and `--threads`.
- **Some cases only:** `--cases 1.0,2,6`. The others are then reported as `skip`.
- **Several cases at once:** `--jobs 2`. This uses jobs x ranks x threads cores.
- `--out` can be any directory. Results of an earlier run in it (`test1.0`, `test2`, ...) are deleted.
- **Radial transport:** `python3 audit/diffusion_test.py --exe ./xcql3d_mpi.wsl_gfortran` and `audit/tolerance_test.py`, with the same option, take half a minute each and also end with `PASSED`.
- **Errors:** `python3 audit/error_test.py --exe ./xcql3d_mpi.wsl_gfortran --np 2` has runs that must fail, and checks that they do. It takes about 10 seconds and also ends with `PASSED`.

The cases are described in `00_Cql3d_Regression_Tests/README_cql3d_tests`.

Options that these tests do not cover are run by `audit/trial_runs.py`. It has no reference results, but shows what a change to the code alters. Run it before and after the change:

```bash
python3 audit/trial_runs.py --exe ./xcql3d_mpi.wsl_gfortran --np 1 --threads 2 --jobs 4 --out ~/trial_before
# change the code and build it again
python3 audit/trial_runs.py --exe ./xcql3d_mpi.wsl_gfortran --np 1 --threads 2 --jobs 4 --out ~/trial_after --against ~/trial_before
```

`FAIL beam` and `FAIL iters` are expected, since their input files are not in the repository.
