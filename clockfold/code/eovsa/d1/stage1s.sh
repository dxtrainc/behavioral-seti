#!/bin/bash
# D1_PREREG stage 1: dry runs (A delays, B wobble, C Test 2) + clock-free characterisation (D). nice 10.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; L=~/eovsa/d1/d1.log; log() { echo "$(date "+%F %T") $*" >> $L; }
P="nice -n 10 /home/dxtra/opt/sunpyenv/bin/python -W ignore"; cd ~/eovsa; log "stage 1 start"
( DRYRUN=1 $P eovsa_scale_aud.py y2019s/red ~/radio/red PR 24 > d1/A_dry.txt 2>&1; log "A dry (delays P+R) done" ) &
( DRYRUN=1 $P wobble_aud.py y2019s/red C,WR,WP 16 > d1/B_dry.txt 2>&1; log "B dry (wobble) done" ) &
( cd ~/newch && $P prep_t2_2019.py > ~/eovsa/d1/C_prep.txt 2>&1 && log "C series built" && $P fold_newch.py ser_t2_2019.npz runs/dry_t2_2019.txt --dry --nproc 16 > ~/eovsa/d1/C_dry.log 2>&1; log "C dry (Test 2) done" ) &
( $P eovsa_auto_char.py y2019s/auto auto_char_2019.npz 16 > d1/D_char.txt 2>&1; log "D clock-free characterisation done" ) &
wait; log "STAGE1_DONE"
