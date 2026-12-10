#!/bin/bash
#SBATCH -J d21power
#SBATCH -w zeus
#SBATCH -A science
#SBATCH -c 2
#SBATCH --mem=8000
#SBATCH --time=01:40:00
#SBATCH -o /home/dxtra/d21/power/slurm_%j.log
cd ~/d21; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
D21_ONLY=B python3 -u d21a.py power d21_params.json targets.npz power &
D21_ONLY=C python3 -u d21a.py power d21_params.json targets.npz power &
wait
