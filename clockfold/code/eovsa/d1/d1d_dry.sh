#!/bin/bash
# D1-D (Tests 10/11) on the full year, CPU backend on zeus (hercules GPU busy / RAM too small for the 16-GB prep).
# Stage 1: preps (dry + registered; clock-free arrays, no fold). Stage 2: DRY folds T11 + T10 in parallel, T11 analysis.
cd ~/eovsa/kf; P="nice -n 10 $HOME/opt/sunpyenv/bin/python -u -W ignore"; L=~/eovsa/d1/d1.log; log() { echo "$(date '+%F %T') $*" >> $L; }
log "D1-D started: kf_prep on y2019s/auto (dry + registered preps), CPU backend"
KF_DRY=1 $P kf_prep.py ../y2019s/auto ../auto_char_2019.npz keys_Q2.npz prep_2019_dry.npz > ../d1/D_prep_dry.txt 2>&1 &
env -u KF_DRY $P kf_prep.py ../y2019s/auto ../auto_char_2019.npz keys_Q2.npz prep_2019.npz > ../d1/D_prep_reg.txt 2>&1 &
wait; log "D1-D preps done"
[ -s prep_2019_dry.npz ] || { log "D1-D dry prep FAILED"; exit 1; }
$P kf_fold_gpu.py prep_2019_dry.npz keys_Q2.npz fold_2019_dry.npz --cpu > ../d1/D_t11_dry_fold.txt 2>&1 &
$P kf10_fold_gpu.py prep_2019_dry.npz t10_2019_dry.npz --cpu > ../d1/D_t10_dry.txt 2>&1 &
wait
$P kf_analyze.py fold_2019_dry.npz keys_Q2.npz > ../d1/D_t11_dry.txt 2>&1
log "D1-D DRY folds done (T11 -> d1/D_t11_dry.txt, T10 -> d1/D_t10_dry.txt)"
