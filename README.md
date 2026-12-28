# cql3d

Bounce-averaged, multi-species, collisional/RF-quasilinear Fokker-Planck code for toroidal plasmas. Inputs are described in `cqlinput_help`, the physics in `README_cql3d_overview` and at http://www.compxco.com/cql3d.html.

## Build

Needs netCDF-Fortran, X11 and PGPLOT. Set `PGPLOT_DIR` to the directory containing `libpgplot`, then run `make -j8 -f` with one of these. Packages and modules are listed at the top of each file.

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

Without `OMP_NUM_THREADS` there is one thread per rank. The fastest solver, PARDISO, needs the Intel MKL library (`intel-oneapi-mkl-classic-devel`) at compile time.

## Test

See `00_Cql3d_Regression_Tests/README_cql3d_tests`.
