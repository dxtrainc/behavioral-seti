#!/bin/bash
#SBATCH -J d7_bench4y
#SBATCH -w hercules
#SBATCH --gres=gpu:a5000:1
#SBATCH -c 4
#SBATCH --mem=15G
#SBATCH --comment=D7
#SBATCH -o /home/dxtra/slurm/d7/runs/synth4y_bench_%j.txt
cd /home/dxtra/slurm/d7; P=/mnt/raid5/d7/synth4y/prep; K=/mnt/raid5/d7/synth4y/keys.npz; O=/mnt/raid5/d7/synth4y/out
nvidia-smi --query-gpu=index,name,memory.used --format=csv,noheader
python3 -W ignore d7_fold2.py $P $K $O --keys 22528:30720 --kd 512 --kf 32
python3 d7_masked.py $O 1e-9
