#!/bin/bash
#SBATCH -J d7_f16_4y
#SBATCH -w hercules
#SBATCH --gres=gpu:a5000:1
#SBATCH -c 4
#SBATCH --mem=15G
#SBATCH --comment=D7
#SBATCH -o /home/dxtra/slurm/d7/runs/f16_4y_%j.txt
cd /home/dxtra/slurm/d7
rm -f /mnt/raid5/d7/synth4y/out_f16/chunk_*.npz
python3 -W ignore d7_fold2.py /mnt/raid5/d7/synth4y/prep /mnt/raid5/d7/synth4y/keys.npz /mnt/raid5/d7/synth4y/out_f16 --keys 22528:30720
python3 d7_masked.py /mnt/raid5/d7/synth4y/out_f16 8.6e-11 | head -3
