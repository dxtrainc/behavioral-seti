#!/bin/bash
# Blind round 10 (BLIND_TEST10_PREREG.txt): the family-rule copies of the registered pipelines on the blinded files ONLY.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=$HOME/radio:$HOME/sdo; R=~/blind/round10; A=$R/analysis; mkdir -p $A; L=$A/run.log
log() { echo "$(date '+%F %T') $*" >> $L; }; P="nice -n 10 /home/dxtra/opt/sunpyenv/bin/python -W ignore"
log "start; commitment $(cut -d' ' -f4 $R/COMMITMENT.txt)"
( cd ~/radio && $P ~/blind/fold_radio_family.py $R/B1.npz 4 > $A/B1_norp.txt 2>&1; log "B1 done" ) &
( cd ~/radio && $P ~/blind/fold_harps_family.py $R/B2.npz 4 > $A/B2_harps.txt 2>&1; log "B2 done" ) &
( cd ~/sdo && FOLD_KMAX=300 FOLD_EPS=1e-4,3e-4,1e-3,3e-3 $P ~/blind/fold_disc16_family.py $R/B3.npz > $A/B3_disc.txt 2>&1; log "B3 disc done" ) &
( cd ~/sdo && FOLD_KMAX=300 FOLD_EPS=1e-3,3e-3,1e-2,3e-2 $P ~/blind/fold_fine_family.py $R/B3.npz 16 > $A/B3_cells.txt 2>&1; log "B3 cells done" ) &
( cd ~/sdo && $P ~/blind/fold_disc16_family.py $R/B4.npz > $A/B4_aia_disc.txt 2>&1; log "B4 done" ) &
wait; log "BLIND10_FOLDS_DONE"
( cd ~/blind && nice -n 10 python3 ~/blind/amend34_auto.py $R > /dev/null 2>&1; log "Amendment 3 step done" )
log "BLIND10_ANALYSIS_DONE"
