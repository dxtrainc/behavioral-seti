#!/bin/bash
# D6 gates G1 (dry seed 1) and G2 (dry seeds 1..50), D6_PREREG.txt. Stops after G1 if it fails. Log ~/d6/d6.log.
cd ~/d6; L=~/d6/d6.log; log() { echo "$(date "+%F %T") $*" >> $L; }
PYB="nice -n 10 python3 -W ignore"
dry() { local s=$(printf %02d $1) extra=$2
  [ -f runs/dry_s${s}_cells.npz ] && [ -f runs/dry_s${s}_disc.npz ] && return
  env FOLD_KMAX=300 DRYRUN=1 D6_DRYSEED=$1 $extra $PYB d6_disc.py combhmiV_all.npz runs/dry_s${s}_disc.npz > runs/dry_s${s}_disc.txt 2>&1
  env FOLD_KMAX=300 DRYRUN=1 D6_DRYSEED=$1 $extra $PYB d6_cells.py combhmiV_all.npz 40 runs/dry_s${s}_cells.npz > runs/dry_s${s}_cells.txt 2>&1
  log "dry seed $1: $(grep -h "D6 THRESHOLDS" runs/dry_s${s}_disc.txt runs/dry_s${s}_cells.txt | cut -c1-60 | tr "\n" "|")"; }
log "D6 GATES start"
dry 1 ""
python3 d6_gate_eval.py G1 > runs/G1.txt 2>&1; r=$?; log "$(tail -1 runs/G1.txt)"
[ $r -ne 0 ] && { log "G1 FAILED: stop (see runs/G1.txt)"; exit 1; }
for s in $(seq 2 50); do dry $s "D6_NOPOSCTL=1"; done
python3 d6_gate_eval.py G2 > runs/G2.txt 2>&1; log "$(tail -1 runs/G2.txt)"
log "D6 GATES done"
