# BUILD=perlmutter-gnu: MPI and threads, Perlmutter (NERSC), GNU compilers
#
# Modules:   module load cpu python      (PrgEnv-gnu, cray-hdf5 and cray-netcdf are loaded
#            at login). Without "cpu" the MPI library for GPUs is linked, and without
#            "python" python3 is version 3.6, too old for make/moddep.py.
# BLAS:      once, make/build_openblas.sh, which puts it in OPENBLASROOT.
#            NOT LibSci, the default of ftn: its LU routines (dgbtrf, dgetrf) give wrong
#            results or crash if several threads call them (26.03, 2026-12-29). With
#            AOCL test 3i (it3drv) crashed, with 8 and 10 threads. See docs/performance.md.
# Build:     make -j8 cql3d BUILD=perlmutter-gnu
# Run:       see make/perlmutter/perl_batchscript_mpi_gnu

MPI        = yes
COMPILER   = ftn

# -fdefault-real-8: constants such as 1.e-3 have no kind, and must have 8 bytes.
CSPECIAL   = -std=legacy -fdefault-real-8 -fdefault-double-8 -fno-realloc-lhs
OPTIMIZE   = -O3
DEBUGFLAGS = -g -O0 -fbacktrace -fcheck=bounds

# ftn finds and links netCDF by itself.
INCLUDE    = -Isrc
NETCDF     =
BLAS      ?= openblas
OPENBLASROOT ?= $(HOME)/opt/openblas/0.3.34
ifeq ($(BLAS),openblas)
LDSPECIAL  = -L$(OPENBLASROOT)/lib -Wl,-rpath,$(OPENBLASROOT)/lib
ifeq ($(wildcard $(OPENBLASROOT)/lib/libopenblas.so),)
ifneq ($(filter cql3d test check check-%,$(MAKECMDGOALS)),)
$(error No libopenblas.so in $(OPENBLASROOT)/lib. Run make/build_openblas.sh, or set OPENBLASROOT)
endif
endif
endif
