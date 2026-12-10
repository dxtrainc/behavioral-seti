#!/bin/bash
#SBATCH -J d22diag
#SBATCH -w zeus
#SBATCH -A science
#SBATCH -c 2
#SBATCH --mem=16000
#SBATCH --time=01:00:00
#SBATCH -o /home/dxtra/d22/diag_%j.log
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd ~/d22 && python3 d22_diag.py
