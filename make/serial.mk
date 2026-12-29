# BUILD=serial: one process, Ubuntu (also WSL2), gfortran
#
# Packages:  sudo apt install gfortran libnetcdf-dev libnetcdff-dev
# Build:     make -j8 cql3d BUILD=serial
# Run:       PATH/exec/xcql3d_serial
#
# BLAS=openblas OPTIMIZE=-O3, and lu_method="grid" in cqlinput, are faster. The
# defaults here need no library, and give the reference results of the tests.

MPI        = no
COMPILER   = gfortran

# -fdefault-real-8: constants such as 1.e-3 have no kind, and must have 8 bytes.
CSPECIAL   = -std=legacy -fdefault-real-8 -fdefault-double-8 -fno-realloc-lhs
OPTIMIZE   = -O1
DEBUGFLAGS = -g -O0 -fbacktrace -fcheck=bounds
BLAS      ?= reference
