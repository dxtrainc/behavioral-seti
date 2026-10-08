#!/bin/bash
# Test 10 registered injections (KEY_FAMILY_PREREG Amendments 2-3): random +-1 key (index -1; Test 10 is key-blind),
# p-mode k=4 and Carrington k=128; eps 1e-5, 1e-4, 1e-3; seeds 1, 2; injected into raw log power BEFORE the cleaning.
cd ~/eovsa/kf; L=~/eovsa/kf/kf10_inject.log; log() { echo "$(date "+%F %T") $*" >> $L; }
one() {  # clock k eps seed
  tag="i10_$1_$2_$3_$4"; KF_INJ="-1,$1,$2,$3,$4" nice -n 10 ~/opt/sunpyenv/bin/python -W ignore kf_prep.py ../q2_2019/auto ../auto_char_Q2.npz keys_Q2.npz $tag.npz > $tag.log 2>&1
  exec 9>~/eovsa/kf/herc.lock; flock 9
  scp -q $tag.npz $GPU_HOST:kf/ && rm -f $tag.npz
  r=$(ssh $GPU_HOST "cd ~/kf && nice -n 10 python3 kf10_fold_gpu.py $tag.npz o_$tag.txt --harm $1:$2 2>&1 | grep ^INJ; rm -f $tag.npz o_$tag.txt")
  flock -u 9
  log "clock $1 k=$2 eps $3 seed $4: $r"
}
i=0; for clk in "pmode 4" "carr 128"; do for eps in 1e-5 1e-4 1e-3; do for seed in 1 2; do
  set -- $clk; grep -q "clock $1 k=$2 eps $eps seed $seed: INJ" $L 2>/dev/null && continue
  one $1 $2 $eps $seed & i=$((i+1)); if (( i % 4 == 0 )); then wait; fi; done; done; done; wait; log "KF10_INJECT_DONE"
