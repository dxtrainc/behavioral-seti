#!/bin/bash
#SBATCH -J d7_senstest
#SBATCH -w zeus
#SBATCH -c 16
#SBATCH --mem=60G
#SBATCH --comment=D7
#SBATCH -o /home/dxtra/slurm/d7/runs/sens_test_%j.txt
cd /home/dxtra/slurm/d7; T=/home/dxtra/d7/synth_red8; K=/home/dxtra/d7/keys_A.npz; export OMP_NUM_THREADS=8
echo "== baseline (no injection): key 2000 carr 128"; python3 -W ignore d7_sens_score.py $T/prep $K 2000 carr 128 | tail -1
for spec in "2000,carr,128,1e-3,0.0" "3000,pmode,4,1e-3,0.0"; do
  IFS=, read ki cl k a ph <<< "$spec"; O=$T/prep_inj_$ki; rm -rf $O
  echo "== inject key $ki $cl k=$k amp $a phase $ph"
  python3 -W ignore d7_prep.py A $O --data $T/data --from 2011-01-01 --to 2011-03-01 --workers 12 --inject $K,$ki,$cl,$k,$a,$ph | grep -E "^DONE"
  python3 -W ignore d7_sens_score.py $O $K $ki $cl $k | tail -1
done
