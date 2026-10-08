#!/bin/bash
# D1-D Test 10 injections, faster schedule (user request 2026-10-07): the 9 runs not yet started; preps ONE AT A TIME (each peaks
# ~47 GB), each fold launched in the background as soon as its prep is done. Same runs, same code, same log as d1d_inject.sh.
cd ~/eovsa/kf; PY="nice -n 10 $HOME/opt/sunpyenv/bin/python -u -W ignore"; L=~/eovsa/d1/D_inject.log; G=~/eovsa/d1/d1.log
log() { echo "$(date '+%F %T') $*" >> $L; }
fold10() {  # tag clock k eps seed
  r=$($PY kf10_fold_gpu.py $1.npz o_$1.txt --cpu --harm $2:$3 2>&1 | grep ^INJ)
  log "T10 clock $2 k=$3 eps $4 seed $5: $r"; rm -f $1.npz o_$1.txt
}
echo "$(date '+%F %T') D1-D Test 10 injections: schedule switched (user request) - old driver stopped after batch 1 (3 folds still running), 9 runs: serial preps, parallel folds (d1/d1d_inj10b.sh)" >> $G
for run in "pmode 4 1e-4 2" "pmode 4 1e-3 1" "pmode 4 1e-3 2" "carr 128 1e-5 1" "carr 128 1e-5 2" "carr 128 1e-4 1" "carr 128 1e-4 2" "carr 128 1e-3 1" "carr 128 1e-3 2"; do
  set -- $run; tag="d1i10_$1_$2_$3_$4"
  grep -q "T10 clock $1 k=$2 eps $3 seed $4: INJ" $L 2>/dev/null && continue
  pgrep -f "kf10_fold_gpu.py $tag.npz" >/dev/null && continue
  env -u KF_DRY KF_INJ="-1,$1,$2,$3,$4" $PY kf_prep.py ../y2019s/auto ../auto_char_2019.npz keys_Q2.npz $tag.npz > $tag.log 2>&1 || { log "T10 clock $1 k=$2 eps $3 seed $4: PREP FAILED"; continue; }
  fold10 $tag $1 $2 $3 $4 &
done
wait
while [ "$(grep -c 'T10 clock .*: INJ' $L)" -lt 12 ] && pgrep -f "kf10_fold_gpu.py d1i10_" >/dev/null; do sleep 120; done
log "T10_INJECT_DONE ($(grep -c 'T10 clock .*: INJ' $L)/12 logged)"; echo "$(date '+%F %T') D1-D Test 10 injections done" >> $G
