#!/bin/bash
# After the forward Q2 run prints DONE: re-fetch 2019-04-01..2019-05-03 for their per-channel autocorrelations only,
# into a separate directory (the registered Part P/R run reads q2_2019/red and must not see files being rewritten),
# then move the spectra into q2_2019/auto.
cd ~/eovsa
log() { echo "$(date '+%F %T') $*" >> eovsa_backfill.log; }
until grep -q "^DONE" eovsa_q2.log; do sleep 600; done
log "forward run done; backfill 2019-04-01..2019-05-03 starting"
EOVSA_AUTO=1 EOVSA_POLS=-5,-6 nice -n 10 ~/opt/sunpyenv/bin/python -W ignore eovsa_pilot.py q2_2019_bf 2019-04-01 2019-05-03 10 >> eovsa_backfill.log 2>&1
mv q2_2019_bf/auto/*.npz q2_2019/auto/ && rm -rf q2_2019_bf; log "BACKFILL_DONE: $(ls q2_2019/auto | wc -l) spectral scan files in q2_2019/auto"
