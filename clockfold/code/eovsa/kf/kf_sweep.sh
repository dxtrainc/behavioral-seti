#!/bin/bash
# SENS_CURVES_PREREG.txt + SENS_CURVES_IMPL2.txt Addendum 2: EOVSA key families (Test 11: keys 1305 broadband Legendre p=83,
# 40 narrow F5 m=4 mod 5) and Test 10 (key-blind incoherent fold), Carrington clock at 8 harmonics over the 1.28-8 h range,
# 2 seeds, injected into raw log power before cleaning (kf_prep KF_INJ), exactly as kf_inject.sh / kf10_inject.sh.
# Hercules folds serialised by herc.lock (production container keeps ~20 GB of the GPU). Resumable: done jobs are skipped.
cd ~/eovsa/kf; L=~/sweeps/kf_sweep.log; log() { echo "$(date '+%F %T') $*" >> $L; }
KS="86 105 141 180 233 305 393 511"
one11() {  # key k eps seed
  tag="sw11_$1_$2_$3_$4"; KF_INJ="$1,carr,$2,$3,$4" nice -n 10 ~/opt/sunpyenv/bin/python -W ignore kf_prep.py ../q2_2019/auto ../auto_char_Q2.npz keys_Q2.npz $tag.npz > $tag.log 2>&1
  exec 9>~/eovsa/kf/herc.lock; flock 9
  scp -q $tag.npz $GPU_HOST:kf/ && rm -f $tag.npz
  r=$(ssh $GPU_HOST "cd ~/kf && KF_KEYSEL=$1 nice -n 10 python3 kf_fold_gpu.py $tag.npz keys_Q2.npz f_$tag.npz > /dev/null 2>&1; python3 -c \"
import numpy as np
F = np.load('f_$tag.npz'); ks = list(F['ks_carr'])
print(' '.join('%.2e' % float(F['rot|%d|carr|0' % p][0, ks.index($2)]) for p in (0, 1)))
\"; rm -f $tag.npz f_$tag.npz")
  flock -u 9; log "T11 key $1 carr k=$2 eps $3 seed $4: p(XX, YY) = $r"
}
one10() {  # k eps seed
  tag="sw10_$1_$2_$3"; KF_INJ="-1,carr,$1,$2,$3" nice -n 10 ~/opt/sunpyenv/bin/python -W ignore kf_prep.py ../q2_2019/auto ../auto_char_Q2.npz keys_Q2.npz $tag.npz > $tag.log 2>&1
  exec 9>~/eovsa/kf/herc.lock; flock 9
  scp -q $tag.npz $GPU_HOST:kf/ && rm -f $tag.npz
  r=$(ssh $GPU_HOST "cd ~/kf && nice -n 10 python3 kf10_fold_gpu.py $tag.npz o_$tag.txt --harm carr:$1 2>&1 | grep ^INJ; rm -f $tag.npz o_$tag.txt")
  flock -u 9; log "T10 carr k=$1 eps $2 seed $3: $r"
}
log "start"; i=0
for k in $KS; do for eps in 1e-4 1e-3 1e-2; do for key in 1305 40; do for seed in 1 2; do
  grep -q "T11 key $key carr k=$k eps $eps seed $seed: p(XX, YY) = [0-9]" $L 2>/dev/null && continue
  one11 $key $k $eps $seed & i=$((i+1)); if (( i % 4 == 0 )); then wait; fi; done; done; done; done; wait; log "T11 sweep done"
for k in $KS; do for eps in 1e-3 1e-2 1e-1; do for seed in 1 2; do
  grep -q "T10 carr k=$k eps $eps seed $seed: INJ" $L 2>/dev/null && continue
  one10 $k $eps $seed & i=$((i+1)); if (( i % 4 == 0 )); then wait; fi; done; done; done; wait; log "KF_SWEEP_DONE"
