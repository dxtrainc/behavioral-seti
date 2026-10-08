#!/bin/bash
# D3a (D3_PREREG.txt): dry run gates the registered run (<= 1/40 wrong clocks, null check 0.5-2%).
cd ~/newch; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; L=runs/d3a_chain.log; log() { echo "$(date '+%F %T') $*" >> $L; }
P="nice -n 10 /home/dxtra/opt/sunpyenv/bin/python"
$P fold_newch.py ser_xrs18.npz runs/dry_xrs18.txt --dry --nproc 3 > runs/dry_xrs18.log 2>&1; log "dry done"
F=$(grep -o "leave-one-out: [0-9]*/40" runs/dry_xrs18.txt | grep -o "[0-9]*/" | tr -d /); N=$(grep -o "null check p<0.01 [0-9.]*%" runs/dry_xrs18.txt | grep -o "[0-9.]*%" | tr -d %)
if [ -n "$F" ] && [ "$F" -le 1 ] && awk -v n="$N" 'BEGIN{exit !(n>=0.5 && n<=2.0)}'; then
  log "dry run calibrated (fires $F, null $N%) -> registered run"
  $P fold_newch.py ser_xrs18.npz runs/reg_xrs18.txt --nproc 15 > runs/reg_xrs18.log 2>&1; log "registered done"
else
  log "DRY RUN NOT CALIBRATED (fires $F, null $N%) -> registered run HELD"
fi
log "D3A_CHAIN_DONE"
