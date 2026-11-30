#!/bin/bash
#SBATCH -J d7b_regA
#SBATCH -w hercules
#SBATCH --gres=gpu:a5000:1
#SBATCH -c 4
#SBATCH --mem=15G
#SBATCH --time=UNLIMITED
#SBATCH --requeue
#SBATCH --comment=D7b
#SBATCH -o /home/dxtra/slurm/d7/runs/d7b_regA_%j.txt
# D7b REGISTERED RUN, segment A (D7b_PREREG ad196a83): rotation clocks only, C7 (d7b_c7_lines.txt 4cda2fa0), true clocks. Resumable (atomic chunks).
cd /home/dxtra/slurm/d7
python3 -W ignore d7_fold2.py /mnt/raid5/d7/real/A /mnt/raid5/d7/real/keys_A.npz /mnt/raid5/d7/real/d7b_A_reg  --c7 /mnt/raid5/d7/real/d7b_c7_lines.txt --c7seg A | grep -E "^v2|DONE|Error|Traceback"
