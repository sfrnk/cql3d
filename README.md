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

All of them include `makefile_common`, which has the source list, the rules and the options (`DEBUG=1`, `BLAS=`, `SPARSELU=`). Add a new source file there.

Makefiles for other machines were removed on 2026-12-27; the last commit that has them is 599bf14.

## Test

See `00_Cql3d_Regression_Tests/README_cql3d_tests`.
