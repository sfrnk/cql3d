#!/bin/bash
# Fast waves with ray data from GENRAY, and beams, in DIII-D: run, and all plots.
# Usage: ./run.sh            THREADS=16 ./run.sh for another number of threads
set -e
cd "$(dirname "$0")"
CQL3D=../..                                  # main directory of the code
DATA=$CQL3D/00_Cql3d_Regression_Tests

# 1. Files that cqlinput names, and the tables of atomic data
ln -sfn $DATA/g122080.03100 g122080.03100              # equilibrium (eqdskin)
ln -sfn $DATA/genrayfw_18rays.nc genrayfw_18rays.nc    # rays from GENRAY (rffile)
ln -sfn $CQL3D/adas_dir adas_dir
ln -sfn $CQL3D/ADPAK_data ADPAK_data

# 2. Run: reads cqlinput here, writes raytracing.nc and raytracing_krf001.nc
export OMP_NUM_THREADS=${THREADS:-10}
mpirun.openmpi -n 1 --bind-to none $CQL3D/xcql3d_mpi.wsl_gfortran > log 2>&1 || { tail -20 log; exit 1; }
grep "END OF CQL3D" log

# 3. Plots: raytracing.pdf
python3 $CQL3D/plot_cql3d.py raytracing.nc
