#!/bin/bash
#SBATCH -J d22var
#SBATCH -w zeus
#SBATCH -A science
#SBATCH -c 60
#SBATCH --mem=200000
#SBATCH --time=02:00:00
#SBATCH -o /home/dxtra/d22/var_%j.log
# pre-seal: check 8.2 for other common-mode settings of the fixed list (null realisations and depth-scrambled sets only), then the power step
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd ~/d22; date
for R in run_raw run_cm; do [ -f $R/maxt.json ] && python3 d22_power.py $R 56 > $R/power.log 2>&1; done
for v in "3.0 2.0" "6.0 2.0" "1.5 2.0" "3.0 0.5" "6.0 0.5" "3.0 0.1"; do set -- $v; d=var_${1}_${2}; mkdir -p $d
  echo "{\"cm\": [$1, $2], \"nref\": 10, \"cm_file\": \"cm_K_all.npz\"}" > $d/params.json
  python3 d22_run.py std $d 56 > $d/std.log 2>&1 && python3 d22_scr.py $d 56 1 > $d/scr.log 2>&1; date; done
