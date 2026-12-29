#!/bin/bash
# ITER with RF diffusion coefficients from a full-wave code: run, and all plots.
# Usage: ./run.sh            THREADS=16 ./run.sh for another number of threads
set -e
cd "$(dirname "$0")"
CQL3D=../..                                  # main directory of the code
DATA=$CQL3D/sample_data/iter_sn2             # large files, not in git

# 1. Files that cqlinput names, and the tables of atomic data
ln -sfn $DATA/eqdsk eqdsk                    # equilibrium
ln -sfn $DATA/du0u0_input_1 du0u0_input_1    # RF coefficients for He3
ln -sfn $DATA/du0u0_input_2 du0u0_input_2    # and for T
ln -sfn $CQL3D/adas_dir adas_dir
ln -sfn $CQL3D/ADPAK_data ADPAK_data

# 2. Run: reads cqlinput here, writes iter.nc
export OMP_NUM_THREADS=${THREADS:-10}
mpirun.openmpi -n 1 --bind-to none $CQL3D/xcql3d_mpi.wsl_gfortran > log 2>&1 || { tail -20 log; exit 1; }
grep "END OF CQL3D" log

# 3. Plots: iter.pdf
python3 $CQL3D/plot_cql3d.py iter.nc
