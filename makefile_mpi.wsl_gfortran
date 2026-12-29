# makefile for the MPI version of CQL3D on WSL2/Ubuntu with gfortran and OpenMPI
#
# Packages:  sudo apt install gfortran libopenmpi-dev openmpi-bin \
#                             libnetcdf-dev libnetcdff-dev \
#                             libopenblas-dev
#            On AMD processors also possible: ./build_aocl.sh, then BLAS=aocl
# Build:     make -j8 -f makefile_mpi.wsl_gfortran
# Run:       export OMP_NUM_THREADS=10
#            mpirun.openmpi -np 1 --bind-to none ./xcql3d_mpi.wsl_gfortran
# Options:   see makefile_common

NAME       = xcql3d_mpi.wsl_gfortran
OBJDIR     = obj_wsl_gfortran
MPI        = yes
# Named explicitly because MPICH can be installed alongside OpenMPI.
COMPILER   = mpifort.openmpi

# -fdefault-real-8 is the setting recommended in README (190724).
CSPECIAL   = -std=legacy -fdefault-real-8 -fdefault-double-8 -fno-realloc-lhs -march=native
# -O3 rather than -O2: gfortran 11 only vectorizes loops at -O3.
OPTIMIZE   = -O3
DEBUGFLAGS = -g -O0 -fbacktrace -fcheck=bounds

include makefile_common
