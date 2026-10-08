#!/bin/bash
# Blind round 1 (BLIND_TEST_PREREG.txt): the registered pipelines (audited copies = registered + masked-candidate rule) on the
# blinded datasets ONLY; nothing reads the original datasets. Settings as each search's audited run.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; R=~/blind/round1; A=$R/analysis; mkdir -p $A; L=$A/run.log; log() { echo "$(date '+%F %T') $*" >> $L; }
P="nice -n 10 /home/dxtra/opt/sunpyenv/bin/python -W ignore"
log "start; commitment $(cut -d' ' -f4 $R/COMMITMENT.txt)"
( cd ~/radio && $P fold_radio_aud.py $R/B1.npz 4 > $A/B1_norp.txt 2>&1; log "B1 done" ) &
( cd ~/radio && $P fold_harps_aud.py $R/B2.npz 4 > $A/B2_harps.txt 2>&1; log "B2 done" ) &
( cd ~/sdo && FOLD_KMAX=300 FOLD_EPS=1e-4,3e-4,1e-3,3e-3 $P fold_disc16_orb_aud.py $R/B3.npz > $A/B3_disc.txt 2>&1; log "B3 disc done" ) &
( cd ~/sdo && FOLD_KMAX=300 FOLD_EPS=1e-3,3e-3,1e-2,3e-2 $P fold_fine_aud.py $R/B3.npz 16 > $A/B3_cells.txt 2>&1; log "B3 cells done" ) &
wait; log "BLIND_ANALYSIS_DONE"
