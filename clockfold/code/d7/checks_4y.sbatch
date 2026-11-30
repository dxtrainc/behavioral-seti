#!/bin/bash
#SBATCH -J d7_checks4y
#SBATCH -w hercules
#SBATCH --gres=gpu:a5000:1
#SBATCH -c 4
#SBATCH --mem=15G
#SBATCH --comment=D7
#SBATCH -o /home/dxtra/slurm/d7/runs/checks_4y_%j.txt
cd /home/dxtra/slurm/d7; P=/mnt/raid5/d7/synth4y/prep; K=/mnt/raid5/d7/synth4y/keys.npz
echo "== DRY (seed 1): planted signals must vanish"
python3 -W ignore d7_fold2.py $P $K /mnt/raid5/d7/synth4y/out_dry1 --keys 22528:30720 --dry 1 | grep -E "^v2|DONE"
python3 d7_analyze.py /mnt/raid5/d7/synth4y/out_dry1 | head -3; python3 d7_masked.py /mnt/raid5/d7/synth4y/out_dry1 8.6e-11 | head -4
echo "== RANDOM KEYS (normal mode)"
python3 -W ignore d7_fold2.py $P $K /mnt/raid5/d7/synth4y/out_rand --keys 87957:89957 | grep -E "DONE"
python3 d7_analyze.py /mnt/raid5/d7/synth4y/out_rand | head -5; python3 d7_masked.py /mnt/raid5/d7/synth4y/out_rand 8.6e-11 | head -4
