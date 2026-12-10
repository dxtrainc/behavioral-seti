#!/bin/bash
#SBATCH -J d22cm
#SBATCH -w zeus
#SBATCH -A science
#SBATCH -c 60
#SBATCH --mem=150000
#SBATCH --time=03:00:00
#SBATCH -o /home/dxtra/d22/cm_%j.log
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd ~/d22 && python3 -c "import d22_lib as B; E=B.epochs(); print('epochs', len(E['t']))" && python3 d22_cm.py 58 && python3 d22_floor.py 34
