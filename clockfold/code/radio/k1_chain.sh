#!/bin/bash
# Pre-registered order (K1_STRUCTURE_PREREG.txt): wait for the time-slide control, apply the GATE, then run the tests.
cd ~/radio
log() { echo "$(date '+%F %T') $*" >> k1_chain.log; }
until grep -q "NoRP 9.4 GHz |z|/sigma .*slides >=" control_k1_slides.txt; do sleep 60; done
n=$(grep "NoRP 9.4 GHz |z|/sigma" control_k1_slides.txt | sed -E 's/.*slides >= : ([0-9]+)\/([0-9]+).*/\1/')
log "time slides finished; NoRP 9.4 GHz slides >= true: $n / 1000"
if [ "$n" -le 10 ]; then
  log "GATE passed (<= 10/1000): running structure tests"
  nice -n 10 python3 -W ignore k1_structure.py red > k1_structure.txt 2>&1; log "K1_STRUCTURE_DONE"
else
  log "GATE failed (> 10/1000): structure tests NOT run, per pre-registration"
fi
