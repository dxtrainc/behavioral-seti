#!/bin/bash
#SBATCH -J d7_preptest
#SBATCH -w zeus
#SBATCH -c 24
#SBATCH --mem=60G
#SBATCH --comment=D7
#SBATCH -o /home/dxtra/slurm/d7/runs/prep_test_%j.txt
cd /home/dxtra/slurm/d7; T=/home/dxtra/d7/synth_prep; rm -rf $T; mkdir -p $T
export OMP_NUM_THREADS=4
echo "== generate"; python3 -W ignore d7_prep_synth.py $T/data 60 1000 5000
echo "== prep segment A"; python3 -W ignore d7_prep.py A $T/prep --data $T/data --from 2011-01-01 --to 2011-03-01 --workers 12; cat $T/prep/prep_log.json
for m in normal dry; do
  D=""; [ $m = dry ] && D="--dry 1"
  for r in 960:1088 4960:5088; do python3 -W ignore d7_fold2.py $T/prep /home/dxtra/d7/keys_A.npz $T/out_$m --keys $r --pmode --cpu $D | grep -E "^v2|^pmode|DONE|Error|Trace" ; done
  echo "== $m"; python3 d7_prep_check.py $T/out_$m 1000 5000
done
