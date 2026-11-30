#!/bin/bash
#SBATCH -J d7_regB
#SBATCH -w hercules
#SBATCH --gres=gpu:a5000:1
#SBATCH -c 4
#SBATCH --mem=15G
#SBATCH --time=UNLIMITED
#SBATCH --requeue
#SBATCH --comment=D7
#SBATCH -o /home/dxtra/slurm/d7/runs/regB_%j.txt
# D7 REGISTERED RUN, segment B (true clocks). Aggregates reported first (background gate per fold type, Amendment 5 draft).
# Resumable: finished chunks are skipped on requeue. Aggregates only are reported (d7_gate.py).
cd /home/dxtra/slurm/d7
python3 -W ignore d7_fold2.py /mnt/raid5/d7/real/B /mnt/raid5/d7/real/keys_B_a4.npz /mnt/raid5/d7/real/B_out_reg --pmode --kf 8 | grep -E "^v2|^pmode|DONE|Error|Traceback|keys [0-9]+-[0-9]+: [0-9]+ s \(despread"
