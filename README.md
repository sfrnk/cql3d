# cql3d

Bounce-averaged, multi-species, collisional/RF-quasilinear Fokker-Planck code for toroidal plasmas. Inputs are described in `cqlinput_help`, the physics in `README_cql3d_overview` and at http://www.compxco.com/cql3d.html.

## Install on Ubuntu or WSL

Tested on Ubuntu 22.04 and 24.04. For WSL, first install Ubuntu from a Windows PowerShell opened as administrator, restart if asked, and open Ubuntu from the start menu. All that follows is typed in Ubuntu.

```powershell
wsl --install -d Ubuntu-24.04
```

**1. Packages.** These must be installed before building:

```bash
sudo apt update
sudo apt install build-essential gfortran git python3 python3-numpy python3-scipy \
    libopenmpi-dev openmpi-bin libnetcdf-dev libnetcdff-dev libx11-dev \
    libopenblas-dev libsuitesparse-dev pgplot5
```

| Packages | Needed for |
|---|---|
| `build-essential`, `gfortran`, `git`, `python3` | all builds (`make` calls a Python script) |
| `libnetcdf-dev`, `libnetcdff-dev`, `libx11-dev`, `pgplot5` | all builds: output files and plots |
| `libopenmpi-dev`, `openmpi-bin`, `libopenblas-dev` | MPI version |
| `libsuitesparse-dev` | UMFPACK, a sparse solver for the MPI version; optional, but much faster for large meshes |
| `python3-numpy`, `python3-scipy` | checking the test results |

If `pgplot5` is not found, run `sudo add-apt-repository multiverse` and `sudo apt update`.

**2. A faster solver (optional).** Take one of the two, depending on the processor.

*Intel processors: MKL.* It has PARDISO, the fastest solver. It comes from Intel's own package repository and takes about 2.3 GB of disk space:

```bash
sudo apt install wget gpg
wget -O- https://apt.repos.intel.com/intel-gpg-keys/GPG-PUB-KEY-INTEL-SW-PRODUCTS.PUB \
  | gpg --dearmor | sudo tee /usr/share/keyrings/oneapi-archive-keyring.gpg > /dev/null
echo "deb [signed-by=/usr/share/keyrings/oneapi-archive-keyring.gpg] https://apt.repos.intel.com/oneapi all main" \
  | sudo tee /etc/apt/sources.list.d/oneAPI.list
sudo apt update
sudo apt install intel-oneapi-mkl-classic-devel
```

The makefile finds MKL and UMFPACK by itself. If you install one of them after building, run `make -f makefile_mpi.wsl_gfortran clean` and build again.

*AMD processors: AOCL,* AMD's BLAS and LAPACK. With it UMFPACK is as fast as PARDISO, so MKL is not needed. It matters most with more than 8 threads. The script is in the directory of the code (step 4), needs no `sudo`, and compiles for 5 to 10 minutes:

```bash
sudo apt install cmake
JOBS=16 ./build_aocl.sh                                # installs to ~/opt/aocl/6.0.0
make -f makefile_mpi.wsl_gfortran clean
make -j8 -f makefile_mpi.wsl_gfortran BLAS=aocl        # instead of the command in step 4
```

`BLAS=aocl` must be given each time you run `make`.

**3. PGPLOT directory.** `PGPLOT_DIR` must be the directory containing `libpgplot.so`, which is `/usr/lib` for the Ubuntu package:

```bash
echo 'export PGPLOT_DIR=/usr/lib' >> ~/.bashrc
source ~/.bashrc
```

**4. Get the code and build it.** On WSL, keep it in the Linux file system (your home directory), not under `/mnt/c`, which is slow.

```bash
git clone https://github.com/sfrnk/cql3d.git
cd cql3d
git checkout f90-openmp                    # until this branch is merged into master
make -j8 -f makefile_mpi.wsl_gfortran      # MPI and threads: xcql3d_mpi.wsl_gfortran
make -j8 -f makefile_gfortran64.Ubuntu     # serial: xcql3d_gfortran64
```

One of the two is enough; the MPI version is the faster one, also on a single computer. Then run the tests, see [below](#test).

## Makefiles

Run `make -j8 -f` with one of these. Packages and modules are listed at the top of each file.

| Makefile | Build |
|---|---|
| `makefile_gfortran64.Ubuntu` | serial, gfortran |
| `makefile_mpi.wsl_gfortran` | MPI, WSL2/Ubuntu, gfortran and OpenMPI |
| `makefile_mpi.wsl_intel` | MPI, WSL2/Ubuntu, Intel ifx and Intel MPI |
| `makefile_mpi_gnu.perl`, `makefile_mpi_intel.perl` | MPI, Perlmutter (NERSC); batch scripts in `perlmutter/` |

All of them include `makefile_common`, which has the source list, the rules and the options (`DEBUG=1`, `BLAS=`, `SPARSELU=`, `OPENMP=`). Add a new source file there.

The Intel and Perlmutter makefiles have not been tried since the conversion to Fortran 90 modules and threads (2026-12-28).

Makefiles for other machines were removed on 2026-12-27; the last commit that has them is 599bf14.

## Run

The MPI version also has OpenMP threads, which need much less memory than ranks. Use one rank per machine or processor, and as many threads as it has cores:

```bash
export OMP_NUM_THREADS=10
mpirun.openmpi -np 1 --bind-to none ./xcql3d_mpi.wsl_gfortran
```

For large meshes, `export GLIBC_TUNABLES=glibc.malloc.hugetlb=1` (large memory pages) saved another 4 to 6 % of the time on an AMD processor. Results are the same.

Without `OMP_NUM_THREADS` there is one thread per rank. The serial version is run as `./xcql3d_gfortran64`.

The program takes no arguments. It reads `cqlinput`, and the files named in it, from the current directory, and writes `<mnemonic>.nc` (results) and `<mnemonic>.ps` (plots) there. Some cases also need links to `adas_dir` and `ADPAK_data` in that directory. A complete run ends with `>>> END OF CQL3D PROGRAM <<<`.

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

The cases are described in `00_Cql3d_Regression_Tests/README_cql3d_tests`.

Options that these tests do not cover are run by `audit/trial_runs.py`. It has no reference results, but shows what a change to the code alters. Run it before and after the change:

```bash
python3 audit/trial_runs.py --exe ./xcql3d_mpi.wsl_gfortran --np 1 --threads 2 --jobs 4 --out ~/trial_before
# change the code and build it again
python3 audit/trial_runs.py --exe ./xcql3d_mpi.wsl_gfortran --np 1 --threads 2 --jobs 4 --out ~/trial_after --against ~/trial_before
```

`FAIL beam` and `FAIL iters` are expected, since their input files are not in the repository.
