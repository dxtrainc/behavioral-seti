#!/bin/bash
# Test 11 registered run: prep on zeus (real clocks) -> copy to hercules -> GPU fold -> analysis. Logged to ~/eovsa/kf/kf_run.log
L=~/eovsa/kf/kf_run.log; log() { echo "$(date '+%F %T') $*" >> $L; }
cd ~/eovsa/kf
nice -n 10 ~/opt/sunpyenv/bin/python -W ignore kf_prep.py ../q2_2019/auto ../auto_char_Q2.npz keys_Q2.npz prep_Q2.npz > prep_Q2.log 2>&1; log "prep: $(tail -1 prep_Q2.log)"
scp -q prep_Q2.npz $GPU_HOST:kf/ && log "copied to hercules"
ssh $GPU_HOST 'cd ~/kf && rm -f prep_Q2_dry.npz && nice -n 10 python3 kf_fold_gpu.py prep_Q2.npz keys_Q2.npz fold_Q2.npz > fold_Q2.log 2>&1 && nice -n 10 python3 kf_analyze.py fold_Q2.npz keys_Q2.npz 12 > analyze_Q2.txt 2>&1'
scp -q $GPU_HOST:kf/analyze_Q2.txt $GPU_HOST:kf/fold_Q2.log . ; log "KF_REGISTERED_DONE"
