#!/bin/bash
# D14 chain (D14_PREREG.txt): dry -> gate -> registered (with injections) -> background-detector control -> background gate.
cd ~/d14; mkdir -p runs; L=~/d14/d14.log; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
P="nice -n 10 $HOME/opt/sunpyenv/bin/python -u -W ignore"; log() { echo "$(date '+%F %T') $*" >> $L; }
log "D14 dry run started"; $P fold_d14.py ser_stix.npz runs/dry_stix.txt --dry --nproc 10 > runs/dry_stix.log 2>&1
NC=$(grep -o "null check p<0.01 [0-9.]*%" runs/dry_stix.txt | grep -o "[0-9.]*%" | tr -d %); WC=$(grep -o "leave-one-out: [0-9]*/40" runs/dry_stix.txt)
log "dry: null check ${NC}%; $WC; $(grep 'final threshold' runs/dry_stix.txt)"
if awk "BEGIN{exit !($NC >= 0.5 && $NC <= 2.0)}"; then
  log "dry gate PASSED -> registered run (with registered injections)"
  $P fold_d14.py ser_stix.npz runs/reg_stix.txt --nproc 10 > runs/reg_stix.log 2>&1; log "registered: $(grep 'final threshold' runs/reg_stix.txt)"
  $P fold_d14.py ser_stixbkg.npz runs/ctl_stixbkg.txt --nproc 10 > runs/ctl_stixbkg.log 2>&1; log "background-detector control done"
  D3=$(grep -o "p<1e-3 [0-9.]*%" runs/dry_stix.txt | grep -o "[0-9.]*" | head -1); R3=$(grep -o "p<1e-3 [0-9.]*%" runs/reg_stix.txt | grep -o "[0-9.]*" | head -1)
  log "BACKGROUND GATE: registered p<1e-3 ${R3}% vs dry ${D3}% -> $(awk "BEGIN{print ($R3 <= 3*$D3) ? \"PASS\" : \"BACKGROUND-DOMINATED\"}")"
else log "dry gate FAILED (null check ${NC}%) -> registered run NOT started; amendment needed"; fi
log "D14 chain finished"
