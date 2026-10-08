#!/bin/bash
# D1-D DRY stage under D1 Amendment 4: dry prep with kf_prep_d1.py (GOLF -1000.3 d), coverage gate, then T11 + T10 dry folds.
cd ~/eovsa/kf; P="nice -n 10 $HOME/opt/sunpyenv/bin/python -u -W ignore"; L=~/eovsa/d1/d1.log; log() { echo "$(date '+%F %T') $*" >> $L; }
log "D1-D dry prep (Amendment 4, kf_prep_d1.py) started"
KF_DRY=1 $P kf_prep_d1.py ../y2019s/auto ../auto_char_2019.npz keys_Q2.npz prep_2019_dry_a4.npz > ../d1/D_prep_dry_a4.txt 2>&1
cov=$(grep -o "p-mode coverage [0-9.]*" ../d1/D_prep_dry_a4.txt | awk '{print $3}')
if [ -z "$cov" ] || ! awk -v c="$cov" 'BEGIN{exit !(c >= 0.80)}'; then log "D1-D dry prep (A4) coverage '$cov' < 0.80 or missing: STOP"; exit 1; fi
log "D1-D dry prep (A4) done, p-mode coverage $cov; dry folds started"
$P kf_fold_gpu.py prep_2019_dry_a4.npz keys_Q2.npz fold_2019_dry_a4.npz --cpu > ../d1/D_t11_dry_a4_fold.txt 2>&1 &
$P kf10_fold_gpu.py prep_2019_dry_a4.npz t10_2019_dry_a4.txt --cpu > ../d1/D_t10_dry_a4.txt 2>&1 &
wait
$P kf_analyze.py fold_2019_dry_a4.npz keys_Q2.npz > ../d1/D_t11_dry_a4.txt 2>&1
log "D1-D DRY (A4) folds done (T11 -> d1/D_t11_dry_a4.txt, T10 -> d1/D_t10_dry_a4.txt)"
