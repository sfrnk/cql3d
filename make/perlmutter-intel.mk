# makefile for the MPI version of CQL3D on Perlmutter (NERSC), Intel compilers
#
# NOT YET TESTED on Perlmutter in this form (2026-12-27), and NOT TRIED anywhere
# since the conversion to modules and OpenMP threads (2026-12-28). It replaces a makefile
# used there in 2023-2026, which lacked several source files needed now. New
# compared with that one: reals promoted to 8 bytes, and LibSci for BLAS.
#
# Modules:   module load PrgEnv-intel cray-hdf5 cray-netcdf
# Build:     make -j8 -f makefile_mpi_intel.perl
# Run:       see perlmutter/perl_batchscript_mpi_intel
# Options:   see makefile_common. BLAS=reference if LibSci gives problems.
#
# Set FORT_BUFFERED=1 in your shell start-up file. Without it, runs that write
# to one file from all ranks were about 3 times slower (YuP, 2017).

NAME       = xcql3d_mpi_intel.perl
OBJDIR     = obj_perl_intel
MPI        = yes
COMPILER   = ftn

# -real-size 64 is the equivalent of gfortran -fdefault-real-8. The other two
# flags are needed for correct results at -O3, see makefile_mpi.wsl_intel.
CSPECIAL   = -real-size 64 -assume norealloc_lhs -fp-model precise -heap-arrays -nowarn
OPTIMIZE   = -O3
DEBUGFLAGS = -g -O0 -traceback -check bounds

# ftn finds and links netCDF and LibSci by itself.
INCLUDE    = -I.
NETCDF     =
BLAS      ?= system

include makefile_common
