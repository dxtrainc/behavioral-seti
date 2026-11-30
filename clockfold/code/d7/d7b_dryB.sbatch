#!/bin/bash
#SBATCH -J d7b_dryB
#SBATCH -w hercules
#SBATCH --gres=gpu:a5000:1
#SBATCH -c 4
#SBATCH --mem=15G
#SBATCH --time=UNLIMITED
#SBATCH --requeue
#SBATCH --comment=D7b
#SBATCH -o /home/dxtra/slurm/d7/runs/d7b_dryB_%j.txt
# D7b G1 DRY RUN, segment B (D7b_PREREG ad196a83): rotation clocks only, C7 (d7b_c7_lines.txt 4cda2fa0), random phase per UT day seed 2. Resumable.
cd /home/dxtra/slurm/d7
python3 -W ignore d7_fold2.py /mnt/raid5/d7/real/B /mnt/raid5/d7/real/keys_B_a4.npz /mnt/raid5/d7/real/d7b_B_dry2 --kf 8 --c7 /mnt/raid5/d7/real/d7b_c7_lines.txt --c7seg B --dry 2 | grep -E "^v2|DONE|Error|Traceback"
