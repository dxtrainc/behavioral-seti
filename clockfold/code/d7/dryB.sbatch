#!/bin/bash
#SBATCH -J d7_dryB
#SBATCH -w hercules
#SBATCH --gres=gpu:a5000:1
#SBATCH -c 4
#SBATCH --mem=15G
#SBATCH --time=UNLIMITED
#SBATCH --requeue
#SBATCH --comment=D7
#SBATCH -o /home/dxtra/slurm/d7/runs/dryB_%j.txt
# D7 DRY-RUN GATE, segment B (D7_PREREG DRY RUN; Amendment 3 (3),(6)): rotation clocks random phase per UT day (seed 1), p-mode clock GOLF -1000.3 d.
# Resumable: finished chunks are skipped on requeue. Aggregates only are reported (d7_gate.py).
cd /home/dxtra/slurm/d7
python3 -W ignore d7_fold2.py /mnt/raid5/d7/real/B /mnt/raid5/d7/real/keys_B_a4.npz /mnt/raid5/d7/real/B_out_dry1 --pmode --kf 8 --dry 1 | grep -E "^v2|^pmode|DONE|Error|Traceback|keys [0-9]+-[0-9]+: [0-9]+ s \(despread"
