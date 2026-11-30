#!/bin/bash
#SBATCH -J d7_pmchecks
#SBATCH -w hercules
#SBATCH --gres=gpu:a5000:1
#SBATCH -c 4
#SBATCH --mem=15G
#SBATCH --comment=D7
#SBATCH -o /home/dxtra/slurm/d7/runs/pm_checks_%j.txt
cd /home/dxtra/slurm/d7; P=/mnt/raid5/d7/synth4y/prep; K=/mnt/raid5/d7/synth4y/keys.npz; O=/mnt/raid5/d7/synth4y; A="--kread 512 --kf 8"
echo "== NO PLANT, 8,192 real keys"
python3 -W ignore d7_pmode.py $P $K $O/out_pm --keys 22528:30720 $A | grep -E "^pmode|DONE"; python3 d7_pm_analyze.py $O/out_pm
echo "== DRY (seed 1)"
python3 -W ignore d7_pmode.py $P $K $O/out_pm_dry1 --keys 22528:30720 --dry 1 $A | grep -E "DONE"; python3 d7_pm_analyze.py $O/out_pm_dry1
echo "== RANDOM KEYS"
python3 -W ignore d7_pmode.py $P $K $O/out_pm_rand --keys 87957:89957 $A | grep -E "DONE"; python3 d7_pm_analyze.py $O/out_pm_rand --thr 1.3e-8
