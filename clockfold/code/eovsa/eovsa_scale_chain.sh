#!/bin/bash
# EOVSA_SCALEUP_PREREG.txt: (1) once >= 5 weeks of Q2 are reduced, a DRYRUN of Part R on the partial data (shifted
# clocks: tests the code, reveals nothing); (2) after the full Q2 download, the registered run of Parts P and R.
cd ~/eovsa
log() { echo "$(date '+%F %T') $*" >> eovsa_scale_chain.log; }
until ls q2_2019/red | grep -q "IDB2019050[6-9]\|IDB201905[1-3]" ; do sleep 600; done
mkdir -p q2_partial && ln -sf "$PWD"/q2_2019/red/IDB20190[45]*.npz q2_partial/ 2>/dev/null
DRYRUN=1 nice -n 10 python3 -W ignore eovsa_scale.py q2_partial ~/radio/red R 32 > eovsa_scale_dryR.txt 2>&1; log "dry run R done"
until grep -q "^DONE" eovsa_q2.log; do sleep 600; done; log "Q2 download done"
nice -n 10 python3 -W ignore eovsa_scale.py q2_2019/red ~/radio/red PR 32 > eovsa_scale_Q2.txt 2>&1; log "EOVSA_SCALE_Q2_DONE"
