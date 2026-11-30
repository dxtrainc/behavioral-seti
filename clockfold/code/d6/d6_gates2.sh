#!/bin/bash
# D6 gate G2, two dry seeds at a time (user request 2026-10-26): same commands as d6_gates.sh, seeds 2..50 in two lanes
# (even / odd); completed seeds are skipped. Statistics unchanged; only scheduling. Then G2 is evaluated.
cd ~/d6; L=~/d6/d6.log; log() { echo "$(date "+%F %T") $*" >> $L; }
PYB="nice -n 10 python3 -W ignore"
dry() { local s=$(printf %02d $1)
  [ -f runs/dry_s${s}_cells.npz ] && [ -f runs/dry_s${s}_disc.npz ] && return
  env FOLD_KMAX=300 DRYRUN=1 D6_DRYSEED=$1 D6_NOPOSCTL=1 $PYB d6_disc.py combhmiV_all.npz runs/dry_s${s}_disc.npz > runs/dry_s${s}_disc.txt 2>&1
  env FOLD_KMAX=300 DRYRUN=1 D6_DRYSEED=$1 D6_NOPOSCTL=1 $PYB d6_cells.py combhmiV_all.npz 40 runs/dry_s${s}_cells.npz > runs/dry_s${s}_cells.txt 2>&1
  log "dry seed $1: $(grep -h "D6 THRESHOLDS" runs/dry_s${s}_disc.txt runs/dry_s${s}_cells.txt | cut -c1-60 | tr "\n" "|")"; }
log "D6 G2 two-lane start"
(for s in $(seq 2 2 50); do dry $s; done) &
(for s in $(seq 3 2 49); do dry $s; done) &
wait
n=$(ls runs/dry_s*_cells.npz | wc -l); log "dry realisations complete: $n"
python3 d6_gate_eval.py G2 > runs/G2.txt 2>&1; log "$(tail -1 runs/G2.txt)"
log "D6 GATES done"
