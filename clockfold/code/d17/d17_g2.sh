#!/bin/bash
# D17 B1 gate G2 dry seeds on one machine: d17_g2.sh FIRST LAST NPROC PYTHON   (skips seeds already done)
cd ~/d17; L=~/d17/d17.log; log() { echo "$(date "+%F %T") [$(hostname)] $*" >> $L; }
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for n in $(seq $1 $2); do s=$(printf %02d $n)
  [ -s runs/b1_dry_s${s}.npz ] && continue
  D17_DRYSEED=$n nice -n 10 $4 -W ignore d17b.py runs/b1_dry_s${s}.npz $3 > runs/b1_dry_s${s}.txt 2>&1
  log "B1 dry seed $n: $(grep -h "THRESHOLDS" runs/b1_dry_s${s}.txt | cut -c1-110)"
done
log "G2 lane $1-$2 done"
