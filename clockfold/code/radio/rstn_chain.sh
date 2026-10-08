#!/bin/bash
# Reduce every RSTN site-year (1980-2026) to 1-s series in red/. Skips site-years already reduced.
cd ~/radio
log() { echo "$(date '+%F %T') $*" >> rstn_chain.log; }
log "start"
for s in learmonth palehua sagamore-hill san-vito; do
  for y in $(seq 1980 2026); do
    [ -d rstn/$s/$y ] || continue
    [ -s red/rstn_${s}_$y.npz ] && continue
    timeout 900 nice -n 10 python3 -W ignore reduce_rstn.py rstn $s $y red/rstn_${s}_$y.npz 16 2>&1 | grep -v '^skip' >> rstn_chain.log
  done
  log "site $s done"
done
log "RSTN_REDUCED"
