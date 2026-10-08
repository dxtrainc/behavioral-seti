#!/bin/bash
# POST-HOC (user request 2026-10-06; not registered): the key-1305 p-mode k=4 eps 1e-4 seed 1 Test 11 injection (full year:
# p 4.1e-22 / 3.3e-25 vs Q2 1.8e-38 / 3.6e-36) repeated on each quarter of y2019s separately, same code and char file, to
# see whether the p-mode coherence loss sits in one quarter (GOLF phase) or everywhere (cleaning). Also the GOLF coverage.
cd ~/eovsa/kf; PY="nice -n 10 $HOME/opt/sunpyenv/bin/python -u -W ignore"; Q=~/eovsa/d1/qcheck; O=~/eovsa/d1/POSTHOC_pm_quarters.txt
mkdir -p $Q; echo "POST-HOC p-mode injection per quarter (key 1305, pmode k=4, eps 1e-4, seed 1); started $(date '+%F %T')" > $O
mk() { mkdir -p $Q/$1/auto; for m in $2; do ln -sf ~/eovsa/y2019s/auto/IDB2019${m}*.npz $Q/$1/auto/ 2>/dev/null; done; }
mk Q1 "02 03"; mk Q2 "04 05 06"; mk Q3 "07 08 09"; mk Q4 "10 11 12"
run() {
  tag=qpm_$1; n=$(ls $Q/$1/auto | wc -l)
  env -u KF_DRY KF_INJ="1305,pmode,4,1e-4,1" $PY kf_prep.py $Q/$1/auto ../auto_char_2019.npz keys_Q2.npz $Q/$tag.npz > $Q/$tag.prep.log 2>&1
  KF_KEYSEL=1305 $PY kf_fold_gpu_inj.py $Q/$tag.npz keys_Q2.npz $Q/f_$tag.npz --cpu > $Q/f_$tag.log 2>&1
  r=$($PY -c "
import numpy as np
F = np.load('$Q/f_$tag.npz'); b = list(F['pm_bits']); print(' '.join('%.2e' % float(F['pm|%d|pmode|0' % p][0, b.index(4)]) for p in (0, 1)))")
  cov=$(grep -o "p-mode coverage [0-9.]*" $Q/$tag.prep.log); days=$(grep -o "[0-9]* observing days" $Q/$tag.prep.log)
  echo "$1: $n scans, $days, $cov: p(XX, YY) = $r" >> $O; rm -f $Q/$tag.npz $Q/f_$tag.npz
}
run Q1 & run Q2 & wait; run Q3 & run Q4 & wait
echo "DONE $(date '+%F %T'); full year (registered injection): 4.14e-22 3.27e-25; Q2 2026-09-30 (q2_2019 + auto_char_Q2): 1.83e-38 3.59e-36" >> $O
