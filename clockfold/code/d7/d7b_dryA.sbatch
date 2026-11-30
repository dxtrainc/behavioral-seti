#!/bin/bash
#SBATCH -J d7b_dryA
#SBATCH -w hercules
#SBATCH --gres=gpu:a5000:1
#SBATCH -c 4
#SBATCH --mem=15G
#SBATCH --time=UNLIMITED
#SBATCH --requeue
#SBATCH --comment=D7b
#SBATCH -o /home/dxtra/slurm/d7/runs/d7b_dryA_%j.txt
# D7b G1 DRY RUN, segment A (D7b_PREREG ad196a83): rotation clocks only, C7 (d7b_c7_lines.txt 4cda2fa0), random phase per UT day seed 2. Resumable.
cd /home/dxtra/slurm/d7
python3 -W ignore d7_fold2.py /mnt/raid5/d7/real/A /mnt/raid5/d7/real/keys_A.npz /mnt/raid5/d7/real/d7b_A_dry2  --c7 /mnt/raid5/d7/real/d7b_c7_lines.txt --c7seg A --dry 2 | grep -E "^v2|DONE|Error|Traceback"
