#!/bin/bash
# Test 22 (TEST22_LIMB_PREREG + Amendments 1-2): dry run gates the registered run (<= 1/40 wrong clocks, null 0.5-2%).
cd ~/newch; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; L=runs/t22_chain.log; log() { echo "$(date '+%F %T') $*" >> $L; }
P="nice -n 10 /home/dxtra/opt/sunpyenv/bin/python"
$P fold_limb.py runs/dry_limb_prof.txt --dry > runs/dry_limb_prof.log 2>&1; log "dry done"
F=$(grep -o "leave-one-out: [0-9]*/40" runs/dry_limb_prof.txt | grep -o "[0-9]*/" | tr -d /); N=$(grep -o "null check p<0.01 [0-9.]*%" runs/dry_limb_prof.txt | grep -o "[0-9.]*%" | tr -d %)
if [ -n "$F" ] && [ "$F" -le 1 ] && awk -v n="$N" 'BEGIN{exit !(n>=0.5 && n<=2.0)}'; then
  log "dry run calibrated (fires $F, null $N%) -> registered run"
  $P fold_limb.py runs/reg_limb_prof.txt > runs/reg_limb_prof.log 2>&1; log "registered done"
else
  log "DRY RUN NOT CALIBRATED (fires $F, null $N%) -> registered run HELD"
fi
log "T22_CHAIN_DONE"
