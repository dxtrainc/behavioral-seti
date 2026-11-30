#!/bin/bash
cd ~/d5; L=~/d5/d5.log; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
P="nice -n 10 $HOME/opt/sunpyenv/bin/python -u -W ignore"; log() { echo "$(date "+%F %T") $*" >> $L; }
val() { grep -o "$2 [0-9.]*%" $1 | head -1 | awk "{print \$NF}" | tr -d %; }
$P fold_d5.py ser_eui.npz runs/reg_eui.txt --nproc 10 > runs/reg_eui.log 2>&1; log "registered: $(grep "final threshold" runs/reg_eui.txt)"
D3=$(val runs/dry_eui.txt "p<1e-3"); R3=$(val runs/reg_eui.txt "p<1e-3")
log "BACKGROUND GATE: registered p<1e-3 ${R3}% vs dry ${D3}% -> $(awk "BEGIN{print ($R3 <= 3*$D3) ? \"PASS\" : \"BACKGROUND-DOMINATED\"}")"
THR=$(grep -o "final threshold [0-9.e+-]*" runs/reg_eui.txt | awk "{print \$3}")
SWEEP_THR=$THR $P fold_d5_sweep.py ser_eui.npz runs/sweep_eui.txt --nproc 10 > runs/sweep_eui.log 2>&1; log "period sweep done"
log "D5 rest finished"
