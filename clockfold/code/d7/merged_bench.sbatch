#!/bin/bash
#SBATCH -J d7_merged
#SBATCH -w hercules
#SBATCH --gres=gpu:a5000:1
#SBATCH -c 4
#SBATCH --mem=15G
#SBATCH --comment=D7
#SBATCH -o /home/dxtra/slurm/d7/runs/merged_bench_%j.txt
cd /home/dxtra/slurm/d7; P=/mnt/raid5/d7/synth4y/prep; K=/mnt/raid5/d7/synth4y/keys.npz; O=/mnt/raid5/d7/synth4y
rm -rf $O/out_merged
python3 -W ignore d7_fold2.py $P $K $O/out_merged --keys 22528:30720 --pmode | grep -E "^v2|^pmode|keys 2[2-9]|keys 30|DONE|Error|Traceback" | tail -8
python3 d7_cmp.py $O/out_merged $O/out_f16 $O/out_pm
