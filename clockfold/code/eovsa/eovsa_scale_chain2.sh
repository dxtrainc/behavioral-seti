#!/bin/bash
# EOVSA_SCALEUP_PREREG.txt + Amendment 1: (1) once Apr 1 - May 30 are reduced (>= 2 cycles of every clock), a DRYRUN of
# Part R on those days (shifted clocks: tests the code, reveals nothing); (2) after the full Q2 download, the registered
# run of Parts P and R, ONLY if the dry run completed ("[R] done").
cd ~/eovsa
log() { echo "$(date '+%F %T') $*" >> eovsa_scale_chain.log; }
until ls q2_2019/red | grep -q "IDB2019053[01]\|IDB201906" ; do sleep 600; done
rm -rf q2_partial2 && mkdir q2_partial2 && ln -sf "$PWD"/q2_2019/red/IDB201904*.npz "$PWD"/q2_2019/red/IDB20190[5][0-2]*.npz "$PWD"/q2_2019/red/IDB2019053[0]*.npz q2_partial2/
log "dry run R (2) on $(ls q2_partial2 | wc -l) scans"
DRYRUN=1 nice -n 10 python3 -W ignore eovsa_scale.py q2_partial2 ~/radio/red R 32 > eovsa_scale_dryR.txt 2>&1; log "dry run R (2) finished"
if ! grep -q "^\[R\] done" eovsa_scale_dryR.txt; then log "DRY RUN FAILED: registered run NOT started"; exit 1; fi
until grep -q "^DONE" eovsa_q2.log; do sleep 600; done; log "Q2 download done"
nice -n 10 python3 -W ignore eovsa_scale.py q2_2019/red ~/radio/red PR 32 > eovsa_scale_Q2.txt 2>&1; log "EOVSA_SCALE_Q2_DONE"
