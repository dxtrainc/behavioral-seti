#!/bin/bash
#SBATCH -J d7_pmnoise
#SBATCH -w hercules
#SBATCH --gres=gpu:a5000:1
#SBATCH -c 4
#SBATCH --mem=15G
#SBATCH --comment=D7
#SBATCH -o /home/dxtra/slurm/d7/runs/pm_noise_%j.txt
cd /home/dxtra/slurm/d7; P=/mnt/raid5/d7/synth4y/prep; K=/mnt/raid5/d7/synth4y/keys.npz; O=/mnt/raid5/d7/synth4y/out_pm_noise
rm -rf $O
python3 -W ignore d7_pmode.py $P $K $O --keys 0:16384 --noise 5 --kread 512 --kf 8 | grep -E "^pmode|DONE|Error"
python3 d7_pm_analyze.py $O
