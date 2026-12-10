#!/bin/bash
#SBATCH -J d21rehearse
#SBATCH -w zeus
#SBATCH -A science
#SBATCH -c 16
#SBATCH --mem=24000
#SBATCH --time=01:30:00
#SBATCH -o /home/dxtra/d21/rehearse/slurm_%j.log
# Rehearsal before sealing: null maps only (dry maps from phase-3 seeds 201..250, which no gate uses). No real map is paired.
cd ~/d21; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for s in d18 d19 d20; do python3 -u d21b_maps.py $s 1 rehearse 1000 50 200 > rehearse/maps_$s.log 2>&1 & done; wait
python3 -u d21b_check.py rehearse
python3 -u d21b_pair.py dry rehearse rehearse 1 16
D21_FAKE=1 python3 -u d21b_inject.py rehearse rehearse 16
