#!/bin/bash
# D1-D registered injections on the full year, CPU backend on zeus (same set as Q2: KEY_FAMILY_PREREG / kf_inject.sh, kf10_inject.sh).
# Test 11: keys 1305 and 40; p-mode k=4 and Carrington k=128; eps 1e-5, 1e-4, 1e-3; seeds 1, 2 (24 runs; fold only the injected
#   key: kf_fold_gpu_inj.py = the hercules copy used for the Q2 injections, KF_KEYSEL; maths identical to the registered fold).
# Test 10: key-blind random +-1 key (-1); same clocks, eps, seeds (12 runs; full fold, report the injected tests only).
# Injection into raw log power BEFORE the cleaning (kf_prep.py KF_INJ), exactly as registered. 3 runs at a time (16-GB preps).
cd ~/eovsa/kf; PY="nice -n 10 $HOME/opt/sunpyenv/bin/python -u -W ignore"; L=~/eovsa/d1/D_inject.log; G=~/eovsa/d1/d1.log
log() { echo "$(date '+%F %T') $*" >> $L; }
prep() { env -u KF_DRY KF_INJ="$2" $PY kf_prep.py ../y2019s/auto ../auto_char_2019.npz keys_Q2.npz $1.npz > $1.log 2>&1; }
one11() {  # key clock k eps seed
  tag="d1i11_$1_$2_$3_$4_$5"; prep $tag "$1,$2,$3,$4,$5" || { log "T11 key $1 clock $2 k=$3 eps $4 seed $5: PREP FAILED"; return; }
  KF_KEYSEL=$1 $PY kf_fold_gpu_inj.py $tag.npz keys_Q2.npz f_$tag.npz --cpu > f_$tag.log 2>&1
  r=$($PY -c "
import numpy as np
F = np.load('f_$tag.npz'); c, k = '$2', int('$3'); out = []
for p in (0, 1):
    if c == 'pmode': b = list(F['pm_bits']); out.append(float(F['pm|%d|pmode|0' % p][0, b.index(k)]))
    else: ks = list(F['ks_' + c]); out.append(float(F['rot|%d|%s|0' % (p, c)][0, ks.index(k)]))
print(' '.join('%.2e' % x for x in out))")
  log "T11 key $1 clock $2 k=$3 eps $4 seed $5: p(XX, YY) = $r"; rm -f $tag.npz f_$tag.npz
}
one10() {  # clock k eps seed
  tag="d1i10_$1_$2_$3_$4"; prep $tag "-1,$1,$2,$3,$4" || { log "T10 clock $1 k=$2 eps $3 seed $4: PREP FAILED"; return; }
  r=$($PY kf10_fold_gpu.py $tag.npz o_$tag.txt --cpu --harm $1:$2 2>&1 | grep ^INJ)
  log "T10 clock $1 k=$2 eps $3 seed $4: $r"; rm -f $tag.npz o_$tag.txt
}
echo "$(date '+%F %T') D1-D registered injections started (T11 24 runs, then T10 12 runs; CPU) -> d1/D_inject.log" >> $G
i=0; for key in 1305 40; do for clk in "pmode 4" "carr 128"; do for eps in 1e-5 1e-4 1e-3; do for seed in 1 2; do
  set -- $clk; grep -q "T11 key $key clock $1 k=$2 eps $eps seed $seed: p" $L 2>/dev/null && continue
  one11 $key $1 $2 $eps $seed & i=$((i+1)); if (( i % 3 == 0 )); then wait; fi; done; done; done; done; wait
log "T11_INJECT_DONE"; echo "$(date '+%F %T') D1-D Test 11 injections done" >> $G
i=0; for clk in "pmode 4" "carr 128"; do for eps in 1e-5 1e-4 1e-3; do for seed in 1 2; do
  set -- $clk; grep -q "T10 clock $1 k=$2 eps $eps seed $seed: INJ" $L 2>/dev/null && continue
  one10 $1 $2 $eps $seed & i=$((i+1)); if (( i % 3 == 0 )); then wait; fi; done; done; done; wait
log "T10_INJECT_DONE"; echo "$(date '+%F %T') D1-D Test 10 injections done" >> $G
