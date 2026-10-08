#!/bin/bash
# POST-HOC (user request 2026-10-06): p-mode decoy diagnostic, key 1305, k=4. Q4 injected (1e-4 seed 1), Q4 clean, Q2 injected.
cd ~/eovsa/kf; PY="nice -n 10 $HOME/opt/sunpyenv/bin/python -u -W ignore"; Q=~/eovsa/d1/qcheck
run() {  # name quarter inj
  if [ -n "$3" ]; then env -u KF_DRY KF_INJ="$3" $PY kf_prep.py $Q/$2/auto ../auto_char_2019.npz keys_Q2.npz $Q/pd_$1.npz > $Q/pd_$1.prep.log 2>&1
  else env -u KF_DRY -u KF_INJ $PY kf_prep.py $Q/$2/auto ../auto_char_2019.npz keys_Q2.npz $Q/pd_$1.npz > $Q/pd_$1.prep.log 2>&1; fi
  KF_KEYSEL=1305 $PY ../d1/kf_fold_pmdump.py $Q/pd_$1.npz keys_Q2.npz $Q/fpd_$1.npz --cpu > $Q/fpd_$1.log 2>&1; rm -f $Q/pd_$1.npz
}
run q4inj Q4 "1305,pmode,4,1e-4,1" & run q4clean Q4 "" & run q2inj Q2 "1305,pmode,4,1e-4,1" & wait
echo "DONE $(date '+%F %T')" > $Q/pd_done.txt
