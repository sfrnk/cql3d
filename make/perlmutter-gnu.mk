# BUILD=perlmutter-gnu: MPI and threads, Perlmutter (NERSC), GNU compilers
#
# NOT YET TESTED on Perlmutter in this form (2026-12-27), and NOT TRIED anywhere
# since the conversion to modules and OpenMP threads (2026-12-28). It replaces a makefile
# used there in 2023-2026, which lacked several source files needed now. New
# compared with that one: reals promoted to 8 bytes, and LibSci for BLAS.
#
# Modules:   module load PrgEnv-gnu cray-hdf5 cray-netcdf
# Build:     make -j8 cql3d BUILD=perlmutter-gnu
# Run:       see make/perlmutter/perl_batchscript_mpi_gnu
# BLAS=reference if LibSci gives problems.
#
# Set FORT_BUFFERED=1 in your shell start-up file. Without it, runs that write
# to one file from all ranks were about 3 times slower (YuP, 2017).

MPI        = yes
COMPILER   = ftn

# -fdefault-real-8: constants such as 1.e-3 have no kind, and must have 8 bytes.
CSPECIAL   = -std=legacy -fdefault-real-8 -fdefault-double-8 -fno-realloc-lhs
OPTIMIZE   = -O3
DEBUGFLAGS = -g -O0 -fbacktrace -fcheck=bounds

# ftn finds and links netCDF and LibSci by itself.
INCLUDE    = -Isrc
NETCDF     =
BLAS      ?= system
