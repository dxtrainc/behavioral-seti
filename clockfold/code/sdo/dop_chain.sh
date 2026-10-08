#!/bin/bash
# DOPPLER_PREREG.txt (sha256 b537e8b9..., 2026-09-28T22:43): after the 2014 pilot finishes, join, combine, and run the
# registered cell and disc folds (no DRYRUN).
cd ~/sdo
log() { echo "$(date "+%F %T") $*" >> dop_chain.log; }
while pgrep -f "dop_pilot.py dop2014" >/dev/null; do sleep 300; done
log "pilot finished: $(ls dop2014/red | wc -l) day files"
~/opt/sunpyenv/bin/python mk_dop_year.py dop2014 redhmiV_2014.npz >> dop_chain.log 2>&1 && python3 combine_years.py combhmiV_2014.npz redhmiV_2014.npz >> dop_chain.log 2>&1 || { log "combine FAILED"; exit 1; }
FOLD_KMAX=300 nice -n 10 python3 -W ignore fold_dop_cells.py combhmiV_2014.npz 16 > fold_dop_2014_cells.txt 2>&1; log "cells done"
FOLD_KMAX=300 nice -n 10 python3 -W ignore fold_dop_disc.py combhmiV_2014.npz > fold_dop_2014_disc.txt 2>&1; log "DOP_2014_DONE"
