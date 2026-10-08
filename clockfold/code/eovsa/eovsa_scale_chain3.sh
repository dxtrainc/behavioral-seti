#!/bin/bash
# EOVSA_SCALEUP_PREREG.txt + Amendments 1-4: dry run (random phase per UT day) with the six Part R clocks on Apr 1 - May 30,
# then, after the full Q2 download, the registered Parts P and R, ONLY if the dry run completed.
cd ~/eovsa
log() { echo "$(date "+%F %T") $*" >> eovsa_scale_chain.log; }
log "dry run R (3, six clocks) on $(ls q2_partial2 | wc -l) scans"
DRYRUN=1 nice -n 10 python3 -W ignore eovsa_scale.py q2_partial2 ~/radio/red R 32 > eovsa_scale_dryR4.txt 2>&1; log "dry run R (3) finished"
if ! grep -q "^\[R\] done" eovsa_scale_dryR4.txt; then log "DRY RUN FAILED: registered run NOT started"; exit 1; fi
until grep -q "^DONE" eovsa_q2.log; do sleep 300; done; log "Q2 download done"
nice -n 10 python3 -W ignore eovsa_scale.py q2_2019/red ~/radio/red PR 32 > eovsa_scale_Q2.txt 2>&1; log "EOVSA_SCALE_Q2_DONE"
