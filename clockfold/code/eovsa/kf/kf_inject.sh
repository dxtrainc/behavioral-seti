#!/bin/bash
# Test 11 registered injections: keys 1305 (leading, Legendre p=83) and 40 (F5 m=4 mod 5); p-mode k=4 and Carrington k=128;
# eps 1e-5, 1e-4, 1e-3 of per-channel power; seeds 1, 2. Injection into raw log power BEFORE the cleaning (kf_prep KF_INJ).
# Each: prep on zeus -> copy -> fold ONLY that key on hercules -> p at the injected clock/harmonic, both polarizations.
cd ~/eovsa/kf; L=~/eovsa/kf/kf_inject.log; log() { echo "$(date '+%F %T') $*" >> $L; }
one() {  # key clock k eps seed
  tag="inj_$1_$2_$3_$4_$5"; KF_INJ="$1,$2,$3,$4,$5" nice -n 10 ~/opt/sunpyenv/bin/python -W ignore kf_prep.py ../q2_2019/auto ../auto_char_Q2.npz keys_Q2.npz $tag.npz > $tag.log 2>&1
  exec 9>~/eovsa/kf/herc.lock; flock 9                      # hercules step one at a time (5-GB loads; 19 GB RAM free there)
  scp -q $tag.npz $GPU_HOST:kf/ && rm -f $tag.npz
  r=$(ssh $GPU_HOST "cd ~/kf && KF_KEYSEL=$1 nice -n 10 python3 kf_fold_gpu.py $tag.npz keys_Q2.npz f_$tag.npz > /dev/null 2>&1; python3 -c \"
import numpy as np
F = np.load('f_$tag.npz'); c, k = '$2', float('$3'); out = []
for p in (0, 1):
    if c == 'pmode':
        b = list(F['pm_bits']); out.append(float(F['pm|%d|pmode|0' % p][0, b.index(int(k))]))
    else:
        ks = list(F['ks_' + c]); out.append(float(F['rot|%d|%s|0' % (p, c)][0, ks.index(int(k))]))
print(' '.join('%.2e' % x for x in out))
\"; rm -f $tag.npz f_$tag.npz")
  flock -u 9
  log "key $1 clock $2 k=$3 eps $4 seed $5: p(XX, YY) = $r"
}
jobs_=()
for key in 1305 40; do for clk in "pmode 4" "carr 128"; do for eps in 1e-5 1e-4 1e-3; do for seed in 1 2; do jobs_+=("$key $clk $eps $seed"); done; done; done; done
done_() { set -- $1; grep -q "key $1 clock $2 k=$3 eps $4 seed $5: p(XX, YY) = [0-9]" $L 2>/dev/null; }
i=0; for j in "${jobs_[@]}"; do done_ "$j" && continue; one $j & i=$((i+1)); if (( i % 4 == 0 )); then wait; fi; done; wait; log "KF_INJECT_DONE"
