# makefile for the MPI version of CQL3D on WSL2/Ubuntu with Intel ifx and Intel MPI
#
# NOT TRIED since the conversion to modules and OpenMP threads (2026-12-28).
#
# Installing the compiler.  oneAPI 2026.1 is the last release supporting
# Ubuntu 22.04, so the versioned packages are used here:
#   wget -O- https://apt.repos.intel.com/intel-gpg-keys/GPG-PUB-KEY-INTEL-SW-PRODUCTS.PUB \
#     | gpg --dearmor | sudo tee /usr/share/keyrings/oneapi-archive-keyring.gpg > /dev/null
#   echo "deb [signed-by=/usr/share/keyrings/oneapi-archive-keyring.gpg] https://apt.repos.intel.com/oneapi all main" \
#     | sudo tee /etc/apt/sources.list.d/oneAPI.list
#   sudo apt update
#   sudo apt install intel-oneapi-compiler-fortran-2026.1 intel-oneapi-mpi-devel-2021.18
# Other packages:  sudo apt install libnetcdf-dev libnetcdff-dev libopenblas-dev
#
# Build:     source /opt/intel/oneapi/setvars.sh
#            make -j8 -f makefile_mpi.wsl_intel
# Run:       mpirun -np 4 ./xcql3d_mpi.wsl_intel
# setvars.sh puts Intel's mpirun first in PATH; use a separate shell for the
# gfortran/OpenMPI version.
# Options:   see makefile_common

NAME       = xcql3d_mpi.wsl_intel
OBJDIR     = obj_wsl_intel
MPI        = yes
COMPILER   = mpiifx

# -real-size 64 is the equivalent of gfortran -fdefault-real-8.
# -heap-arrays avoids stack overflows from large automatic arrays.
# Keep both -fp-model precise and -heap-arrays: at -O3 without them, currents in
# regression test 5 were wrong by 10-20%, with no gain in speed.
CSPECIAL   = -real-size 64 -assume norealloc_lhs -fp-model precise -heap-arrays -nowarn -xHost
OPTIMIZE   = -O3
DEBUGFLAGS = -g -O0 -traceback -check bounds

include makefile_common
