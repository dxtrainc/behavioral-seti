#!/bin/bash
# D1-D registered Test 11 fold (its dry gate passed: random keys 0.00%, 0/40, null 0.70%), then the decision rules.
cd ~/eovsa/kf; P="nice -n 10 $HOME/opt/sunpyenv/bin/python -u -W ignore"; L=~/eovsa/d1/d1.log; log() { echo "$(date '+%F %T') $*" >> $L; }
log "D1-D Test 11 DRY gate PASSED (random keys 0.00% <= 2.5%, 0/40 wrong clocks, null 0.70%); registered Test 11 fold started (prep_2019.npz)"
env -u KF_DRY $P kf_fold_gpu.py prep_2019.npz keys_Q2.npz fold_2019.npz --cpu > ../d1/D_t11_reg_fold.txt 2>&1
$P kf_analyze.py fold_2019.npz keys_Q2.npz > ../d1/D_t11_reg.txt 2>&1
log "D1-D registered Test 11 done -> d1/D_t11_reg.txt"
