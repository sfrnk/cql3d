# BUILD=mpi: MPI and threads, Ubuntu (also WSL2), gfortran and Open MPI
#
# Packages:  sudo apt install gfortran libopenmpi-dev openmpi-bin \
#                             libnetcdf-dev libnetcdff-dev libopenblas-dev
#            On AMD processors also possible: make/build_aocl.sh, then BLAS=aocl
# Build:     make -j8 cql3d
# Run:       export OMP_NUM_THREADS=10
#            mpirun.openmpi -np 1 --bind-to none PATH/exec/xcql3d_mpi

MPI        = yes
# Named explicitly because MPICH can be installed alongside Open MPI.
COMPILER   = mpifort.openmpi

# -fdefault-real-8: constants such as 1.e-3 have no kind, and must have 8 bytes.
CSPECIAL   = -std=legacy -fdefault-real-8 -fdefault-double-8 -fno-realloc-lhs -march=native
# -O3 rather than -O2: gfortran 11 only vectorizes loops at -O3.
OPTIMIZE   = -O3
# For the NBI routines (see FASTFILES in common.mk). The first option is needed for threads,
# the second for tests on NaN; both cost nothing. Do not link with -Ofast: that sets tiny
# numbers to zero in the whole code.
FASTFLAGS  = -Ofast -fno-allow-store-data-races -fno-finite-math-only
DEBUGFLAGS = -g -O0 -fbacktrace -fcheck=bounds
