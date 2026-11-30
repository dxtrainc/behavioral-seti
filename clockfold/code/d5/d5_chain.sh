#!/bin/bash
# D5 chain (D5_PREREG.txt), armed to start when the stream finishes: series -> dry -> gate -> registered (with injections)
# -> background gate -> period sweep. Folds on zeus CPU with the sunpy environment.
cd ~/d5; mkdir -p runs; L=~/d5/d5.log; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
P="nice -n 10 $HOME/opt/sunpyenv/bin/python -u -W ignore"; log() { echo "$(date '+%F %T') $*" >> $L; }
until grep -q "^.*DONE images" stream.log; do sleep 600; done
log "stream done: $(grep 'DONE images' stream.log | tail -1)"
(cd red && sha256sum *.npz) > d5_red.sha256
$P prep_d5.py > runs/prep.log 2>&1; log "series: $(head -1 runs/prep.log | cut -c1-240)"
python3 - <<PY
import os
s = open(os.path.expanduser("~/d4/fold_d4_sweep.py")).read()
a = 'MINBIT, PMAXD, ALPHA, WIN = float(Z["minbit"]), 3.5, 0.005, 27.0   # D4: alpha 0.005 per spacecraft (Bonferroni over two runs)'
assert s.count(a) == 1; s = s.replace(a, 'MINBIT, PMAXD, ALPHA, WIN = float(Z["minbit"]), 3.5, 0.01, 27.0    # D5: alpha 0.01 (single run)')
open(os.path.expanduser("~/d5/fold_d5_sweep.py"), "w").write(s.replace("[D4 SWEEP copy", "[D5 SWEEP copy (D5_PREREG.txt; alpha 0.01)] [D4 SWEEP copy", 1))
PY
sha256sum ser_eui.npz prep_d5.py fold_d5.py fold_d5_sweep.py d5_stream.py > d5_series.sha256
log "dry run started"; $P fold_d5.py ser_eui.npz runs/dry_eui.txt --dry --nproc 10 > runs/dry_eui.log 2>&1
NC=$(grep -o "null check p<0.01 [0-9.]*%" runs/dry_eui.txt | grep -o "[0-9.]*" | head -1); log "dry: null ${NC}%; $(grep -o 'leave-one-out: [0-9]*/40' runs/dry_eui.txt); $(grep 'final threshold' runs/dry_eui.txt)"
if awk "BEGIN{exit !($NC >= 0.5 && $NC <= 2.0)}"; then
  log "dry gate PASSED -> registered run"; $P fold_d5.py ser_eui.npz runs/reg_eui.txt --nproc 10 > runs/reg_eui.log 2>&1
  log "registered: $(grep 'final threshold' runs/reg_eui.txt)"
  D3=$(grep -o "p<1e-3 [0-9.]*%" runs/dry_eui.txt | grep -o "[0-9.]*" | head -1); R3=$(grep -o "p<1e-3 [0-9.]*%" runs/reg_eui.txt | grep -o "[0-9.]*" | head -1)
  log "BACKGROUND GATE: registered p<1e-3 ${R3}% vs dry ${D3}% -> $(awk "BEGIN{print ($R3 <= 3*$D3) ? \"PASS\" : \"BACKGROUND-DOMINATED\"}")"
  THR=$(grep -o "final threshold [0-9.e+-]*" runs/reg_eui.txt | awk '{print $3}')
  SWEEP_THR=$THR $P fold_d5_sweep.py ser_eui.npz runs/sweep_eui.txt --nproc 10 > runs/sweep_eui.log 2>&1; log "period sweep done"
else log "dry gate FAILED (null ${NC}%) -> registered run NOT started; amendment needed"; fi
log "D5 chain finished"
