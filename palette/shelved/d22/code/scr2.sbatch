#!/bin/bash
#SBATCH -J d22scr2
#SBATCH -w zeus
#SBATCH -A science
#SBATCH -c 60
#SBATCH --mem=200000
#SBATCH --time=01:00:00
#SBATCH -o /home/dxtra/d22/scr2_%j.log
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd ~/d22; date; for R in run_cm run_raw; do python3 d22_scr2.py $R 56 1.5; done; python3 d22_scr2.py run_cm 56 0.75; date
