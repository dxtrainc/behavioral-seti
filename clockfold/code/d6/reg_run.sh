#!/bin/bash
# D6 registered run (D6_PREREG.txt): true clocks, disc then cells, with injections; G3 is read from the aggregate lines first.
cd ~/d6; L=~/d6/d6.log; log() { echo "$(date "+%F %T") $*" >> $L; }
log "REGISTERED RUN start (G1, G2 passed)"
FOLD_KMAX=300 nice -n 10 python3 -W ignore d6_disc.py combhmiV_all.npz runs/reg_disc.npz > runs/reg_disc.txt 2>&1; log "registered disc done"
FOLD_KMAX=300 nice -n 10 python3 -W ignore d6_cells.py combhmiV_all.npz 60 runs/reg_cells.npz > runs/reg_cells.txt 2>&1; log "registered cells done"
log "REGISTERED RUN done"
