#!/bin/bash
# D6b gates and registered run (D6b_PREREG + AMENDMENT 1; G0-A1 PASSED 2026-11-11). G1 (seed 201, with the G4 rotation printout)
# -> G1 + G4 evaluation -> G2 seeds 202..250 in two lanes -> G2 evaluation -> registered run (true clocks, injections, band-wide)
# -> G3 from aggregate counts only. Stops at the first failed gate. Log ~/d6b/d6b.log.
cd ~/d6b; L=~/d6b/d6b.log; log() { echo "$(date "+%F %T") $*" >> $L; }
PYB="nice -n 10 python3 -W ignore"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
dry() { local s=$1 extra=$2; [ -f runs/dry_s${s}_cells.npz ] && return
  env FOLD_KMAX=300 DRYRUN=1 D6_DRYSEED=$s $extra $PYB d6b_cells.py combhmiV_d6b.npz 40 runs/dry_s${s}_cells.npz > runs/dry_s${s}_cells.txt 2>&1
  log "dry seed $s: $(grep -h "D6 THRESHOLDS" runs/dry_s${s}_cells.txt | cut -c1-90)"; }
log "CHAIN start"
dry 201 ""
python3 d6b_gate_eval.py G1 > runs/G1.txt 2>&1; r1=$?; log "$(tail -1 runs/G1.txt)"
python3 d6b_gate_eval.py G4 > runs/G4.txt 2>&1; r4=$?; log "$(tail -1 runs/G4.txt)"
[ $r1 -ne 0 ] && { log "G1 FAILED: stop"; exit 1; }
[ $r4 -ne 0 ] && { log "G4 FAILED: stop (rotation control; examine before anything is read)"; exit 1; }
(for s in $(seq 202 2 250); do dry $s "D6_NOPOSCTL=1"; done) &
(for s in $(seq 203 2 249); do dry $s "D6_NOPOSCTL=1"; done) &
wait
python3 d6b_gate_eval.py G2 > runs/G2.txt 2>&1; r2=$?; log "$(tail -1 runs/G2.txt)"
[ $r2 -ne 0 ] && { log "G2 FAILED: stop (falls back to Bonferroni / LOO per D6 C4; decide before the registered run)"; exit 1; }
log "REGISTERED RUN start"
env FOLD_KMAX=300 FOLD_EPS=0.3,1,3,10 $PYB d6b_cells.py combhmiV_d6b.npz 60 runs/reg_cells.npz > runs/reg_cells.txt 2>&1; log "registered run done"
python3 d6b_gate_eval.py G3 > runs/G3.txt 2>&1; log "$(tail -1 runs/G3.txt)"
log "CHAIN done"
