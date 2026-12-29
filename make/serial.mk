# makefile for the serial version of CQL3D on Ubuntu (also WSL2) with gfortran
#
# Packages:  sudo apt install gfortran libnetcdf-dev libnetcdff-dev
# Build:     make -j8 -f makefile_gfortran64.Ubuntu
# Run:       ./xcql3d_gfortran64
# Options:   see makefile_common. BLAS=openblas OPTIMIZE=-O3, and
#            lu_method="grid" in cqlinput, are faster; the defaults here need no library and give the
#            reference results of the regression tests.

NAME       = xcql3d_gfortran64
OBJDIR     = obj_gfortran64
MPI        = no
COMPILER   = gfortran

# -fdefault-real-8 is the setting recommended in README (190724).
CSPECIAL   = -std=legacy -fdefault-real-8 -fdefault-double-8 -fno-realloc-lhs
OPTIMIZE   = -O1
DEBUGFLAGS = -g -O0 -fbacktrace -fcheck=bounds
BLAS      ?= reference

include makefile_common
