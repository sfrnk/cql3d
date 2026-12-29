# BUILD=mpi: MPI and threads, Ubuntu (also WSL2), gfortran and Open MPI
#
# Packages:  sudo apt install gfortran libopenmpi-dev openmpi-bin \
#                             libnetcdf-dev libnetcdff-dev libopenblas-dev
# AMD:       On AMD processors LTO=1 is set below, from the vendor of the CPU; LTO=0
#            switches it off. BLAS=aocl is possible after make/build_aocl.sh, but no
#            faster than OpenBLAS. See docs/performance.md.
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
# Link-time optimization, by itself on AMD. On a Ryzen 9 5950X 2% faster in ITER with 1
# step, and 5-8% in test 3 with 10 steps, since small routines are inlined in impavnc0.
# Not measured on Intel. zfreya and mpi_m stay without it, see common.mk.
ifndef LTO
LTO       := $(if $(shell grep -m1 AuthenticAMD /proc/cpuinfo 2>/dev/null),1,0)
endif
ifeq ($(LTO),1)
OPTIMIZE   = -O3 -flto
ifneq ($(DEBUG),1)
LDSPECIAL  = -O3 -march=native -flto=auto
endif
endif
DEBUGFLAGS = -g -O0 -fbacktrace -fcheck=bounds
