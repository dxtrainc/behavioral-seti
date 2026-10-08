#!/bin/bash
# D1-D: wait for the Test 10 dry run (Amendment 4), check its registered gate mechanically, then run the registered Test 10.
# Gate (KEY_FAMILY_PREREG Amendment 3 / D1 DRY RUNS): null check p<0.01 in 0.5-2% and <= 1 of 40 wrong clocks firing.
cd ~/eovsa/kf; P="nice -n 10 $HOME/opt/sunpyenv/bin/python -u -W ignore"; L=~/eovsa/d1/d1.log; log() { echo "$(date '+%F %T') $*" >> $L; }
while ! grep -q "D1-D DRY (A4) folds done" $L; do sleep 120; done
D=../d1/D_t10_dry_a4.txt
nc=$(grep -o "null check p<0.01 [0-9.]*%" $D | head -1 | grep -o "[0-9.]*%" | tr -d %)
fi=$(grep -o "leave-one-out: [0-9]*/40" $D | head -1 | grep -o "[0-9]*/" | tr -d /)
if [ -z "$nc" ] || [ -z "$fi" ]; then log "D1-D Test 10 dry gate: could not parse ($D); registered Test 10 NOT started"; exit 1; fi
if awk -v n="$nc" -v f="$fi" 'BEGIN{exit !(n >= 0.5 && n <= 2.0 && f <= 1)}'; then
  log "D1-D Test 10 DRY gate PASSED (null check $nc%, $fi/40 wrong clocks fire); registered Test 10 started (prep_2019.npz)"
  env -u KF_DRY $P kf10_fold_gpu.py prep_2019.npz t10_2019.txt --cpu > ../d1/D_t10_reg.txt 2>&1
  log "D1-D registered Test 10 done -> d1/D_t10_reg.txt"
else
  log "D1-D Test 10 DRY gate FAILED (null check $nc%, $fi/40 wrong clocks fire); registered Test 10 NOT started - needs an amendment"
fi
