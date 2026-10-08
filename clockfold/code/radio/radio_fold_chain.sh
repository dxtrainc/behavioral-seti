#!/bin/bash
# Radio disc searches: RSTN (after its reduction), then NoRP (after its download + reduction).
cd ~/radio
log() { echo "$(date '+%F %T') $*" >> radio_fold_chain.log; }
until grep -q RSTN_REDUCED rstn_chain.log; do sleep 60; done
nice -n 10 python3 -W ignore radio_1min.py rstn red rstn1min.npz > rstn1min.log 2>&1; log "rstn 1-min built"
nice -n 10 python3 -W ignore fold_radio.py rstn1min.npz 8 > fold_radio_rstn.txt 2>&1; log "RSTN fold done"
until grep -q NORP_REDUCED norp_chain.log 2>/dev/null; do sleep 120; done
nice -n 10 python3 -W ignore radio_1min.py norp red norp1min.npz > norp1min.log 2>&1; log "norp 1-min built"
nice -n 10 python3 -W ignore fold_radio.py norp1min.npz 4 > fold_radio_norp.txt 2>&1; log "RADIO_FOLDS_COMPLETE"
