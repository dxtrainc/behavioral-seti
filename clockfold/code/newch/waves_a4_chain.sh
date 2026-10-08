#!/bin/bash
# Test 20 rerun under COMMON Amendment 4 (seen): mask 00:55-01:20 UTC, day notch; dry run gates the registered run; then Test 24 on the same data.
cd ~/newch; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; L=runs/waves_a4_chain.log; log() { echo "$(date '+%F %T') $*" >> $L; }
P="nice -n 10 /home/dxtra/opt/sunpyenv/bin/python"
$P - <<'PY'
import numpy as np
Z = np.load("ser_waves.npz"); T = Z["t"]; R = Z["R"].copy(); mod = (T % 1.0) * 1440
m = (mod >= 55) & (mod < 80); R[m] = np.nan
np.savez("ser_waves_a4.npz", t=T, R=R, names=Z["names"], kind="waves", minbit=Z["minbit"], daynotch=True)
print("masked minutes fraction", m.mean())
PY
log "ser_waves_a4 built"
$P fold_newch.py ser_waves_a4.npz runs/dry_waves_a4.txt --dry --nproc 28 > runs/dry_waves_a4.log 2>&1; log "dry done"
F=$(grep -o "leave-one-out: [0-9]*/40" runs/dry_waves_a4.txt | grep -o "[0-9]*/" | tr -d /); N=$(grep -o "null check p<0.01 [0-9.]*%" runs/dry_waves_a4.txt | grep -o "[0-9.]*%" | tr -d %)
if [ -n "$F" ] && [ "$F" -le 1 ] && awk -v n="$N" 'BEGIN{exit !(n>=0.5 && n<=2.0)}'; then
  log "dry run calibrated (fires $F, null $N%) -> registered rerun"
  $P fold_newch.py ser_waves_a4.npz runs/reg_waves_a4.txt --nproc 24 > runs/reg_waves_a4.log 2>&1; log "registered rerun done"
  $P fold_newch.py ser_waves_a4.npz runs/t24/waves_a4_const.txt --const --nproc 24 > runs/t24/waves_a4_const.log 2>&1; log "Test 24 on WAVES done"
else
  log "DRY RUN NOT CALIBRATED (fires $F, null $N%) -> registered run HELD per Amendment 4"
fi
log "WAVES_A4_CHAIN_DONE"
