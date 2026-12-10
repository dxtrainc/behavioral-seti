#!/bin/bash
#SBATCH -J d22run
#SBATCH -w zeus
#SBATCH -A science
#SBATCH -c 60
#SBATCH --mem=200000
#SBATCH --time=01:30:00
#SBATCH -o /home/dxtra/d22/run_%j.log
# usage: sbatch run.sbatch <run_dir>   (pre-seal: null realisations, scrambled sets, power on a null background; never mode real)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd ~/d22 && R=$1 && date && python3 d22_run.py std $R 56 && python3 d22_scr.py $R 56 1 && python3 d22_run.py maxt $R 56 && python3 d22_power.py $R 56; date
