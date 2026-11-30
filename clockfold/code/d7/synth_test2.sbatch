#!/bin/bash
#SBATCH -J d7_synth_fold2
#SBATCH -w hercules
#SBATCH --gres=gpu:a5000:1
#SBATCH -c 4
#SBATCH --mem=14G
#SBATCH --comment=D7
#SBATCH -o /home/dxtra/slurm/d7/runs/synth_fold2_%j.txt
cd /home/dxtra/slurm/d7
P=/mnt/raid5/d7/synth/prep; K=/mnt/raid5/d7/synth/keys.npz; O=/mnt/raid5/d7/synth/out2
python3 -W ignore d7_fold2.py $P $K $O --keys 800:900 --kd 100 --kf 32
python3 -W ignore d7_fold2.py $P $K $O --keys 2000:2242 --kd 121 --kf 32
