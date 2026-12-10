#!/bin/bash
#SBATCH -J d22cm2
#SBATCH -w zeus
#SBATCH -A science
#SBATCH -c 60
#SBATCH --mem=150000
#SBATCH --time=03:00:00
#SBATCH -o /home/dxtra/d22/cm2_%j.log
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd ~/d22 && python3 d22_cm.py 58 0 cm_K_all.npz && python3 d22_floor.py 34 20000 cm_K_all.npz PRESEAL_8_1_FLOOR_ALLREFS.txt
