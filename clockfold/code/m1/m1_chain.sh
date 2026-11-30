#!/bin/bash
# M1 phase 1 (M1_PREREG.txt): repeat four registered runs with 1,000 max-T clocks; then check exact reproduction.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
L=~/m1/m1.log; log() { echo "$(date '+%F %T') $*" >> $L; }
P="nice -n 10 /home/dxtra/opt/sunpyenv/bin/python"
run() { local dir=$1 script=$2 ser=$3 tag=$4 np=$5 reg=$6
  cd $dir; log "$tag start"
  $P $script $ser ~/m1/runs/${tag}_maxT.txt --nproc $np > ~/m1/runs/${tag}_maxT.log 2>&1
  log "$tag done"
  # reproduction check: the registered lines must match the sealed run
  for pat in "tests counted" "leave-one-out" "final threshold"; do
    a=$(grep -m1 "$pat" $reg); b=$(grep -m1 "$pat" ~/m1/runs/${tag}_maxT.txt)
    [ "$a" = "$b" ] && log "$tag REPRODUCED: $pat" || log "$tag MISMATCH: $pat | sealed: $a | m1: $b"
  done
  a=$(grep -m3 -E "^  [0-9.]+e-[0-9]+ " $reg | md5sum); b=$(grep -m3 -E "^  [0-9.]+e-[0-9]+ " ~/m1/runs/${tag}_maxT.txt | md5sum)
  [ "$a" = "$b" ] && log "$tag REPRODUCED: leading tests" || log "$tag MISMATCH: leading tests"
  log "$tag: $(grep -m1 "M1 MAX-T" ~/m1/runs/${tag}_maxT.txt | cut -c1-200)"; }
log "M1 chain start"
run ~/d5 m1_fold_d5.py ser_eui.npz D5 10 ~/d5/runs/reg_eui.txt
run ~/d14 m1_fold_d14.py ser_stix.npz D14 10 ~/d14/runs/reg_stix.txt
run ~/newch m1_fold_newch.py ser_euvs18.npz D3b 30 ~/newch/runs/reg_euvs18.txt
run ~/newch m1_fold_newch.py ser_xrs18.npz D3a 15 ~/newch/runs/reg_xrs18.txt
log "M1_CHAIN_DONE"
