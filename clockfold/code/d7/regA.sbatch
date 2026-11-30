#!/bin/bash
#SBATCH -J d7_regA
#SBATCH -w hercules
#SBATCH --gres=gpu:a5000:1
#SBATCH -c 4
#SBATCH --mem=15G
#SBATCH --time=UNLIMITED
#SBATCH --requeue
#SBATCH --comment=D7
#SBATCH -o /home/dxtra/slurm/d7/runs/regA_%j.txt
# D7 REGISTERED RUN, segment A (true clocks). Aggregates reported first (background gate: fraction below 1e-3 <= 3x dry).
# Resumable: finished chunks are skipped on requeue. Resumable.
cd /home/dxtra/slurm/d7
python3 -W ignore d7_fold2.py /mnt/raid5/d7/real/A /mnt/raid5/d7/real/keys_A.npz /mnt/raid5/d7/real/A_out_reg --pmode | grep -E "^v2|^pmode|DONE|Error|Traceback|keys [0-9]+-[0-9]+: [0-9]+ s \(despread"
