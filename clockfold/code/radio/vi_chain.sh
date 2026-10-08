#!/bin/bash
# NORP_VI_PREREG.txt: search A (rotation clocks, 1-min V/I) then search B (p-mode clock, 10-s V/I).
cd ~/radio
log() { echo "$(date '+%F %T') $*" >> vi_chain.log; }
nice -n 10 python3 -W ignore radio_1min.py norpv red norpv1min.npz > norpv1min.log 2>&1; log "V/I 1-min built"
FOLD_EPS=1e-5,3e-5,1e-4,3e-4 nice -n 10 python3 -W ignore fold_radio.py norpv1min.npz 4 > fold_vi_rot.txt 2>&1; log "search A done"
NORP_KEY=vfrac FOLD_EPS=1e-5,3e-5,1e-4 nice -n 10 python3 -W ignore fold_norp_pmode.py red 8 > fold_vi_pmode.txt 2>&1; log "VI_SEARCHES_COMPLETE"
