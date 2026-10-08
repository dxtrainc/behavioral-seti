#!/bin/bash
# After the NoRP mirror finishes: reduce every year (1994-2026) to 1-s series in red/.
cd ~/radio
log() { echo "$(date '+%F %T') $*" >> norp_chain.log; }
until grep -q '^DONE' fetch_norp.log; do sleep 120; done; log "download done: $(find norp -name '*.fits.gz' | wc -l) files"
for y in $(seq 1994 2026); do
  [ -d norp/$y ] || continue
  nice -n 10 python3 -W ignore reduce_norp.py norp $y red/norp_$y.npz 16 >> norp_chain.log 2>&1
done
log "NORP_REDUCED"
