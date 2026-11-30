#!/bin/bash
cd ~/d12; L=~/d12/d12.log; log() { echo "$(date '+%F %T') $*" >> $L; }
log "dry run: scrambles 3-20 (9 parallel)"
seq 3 20 | xargs -P 9 -I{} sh -c 'f=runs/scr$(printf %02d {}).pkl; [ -f $f ] || nice -n 10 python3 -W ignore d12_run.py {} $f > runs/scr$(printf %02d {}).log 2>&1'
python3 -W ignore d12_gate.py runs > runs/D12_dry_gate.txt 2>&1; log "dry gate: $(grep -o 'PASS\|FAIL' runs/D12_dry_gate.txt | head -1); $(grep -o 'FINAL THRESHOLD [0-9.e+-]*' runs/D12_dry_gate.txt)"
if grep -q "PASS" runs/D12_dry_gate.txt; then
  nice -n 10 python3 -W ignore d12_run.py 0 runs/reg.pkl > runs/reg.log 2>&1; log "REGISTERED run done"
  python3 -W ignore d12_gate.py runs --real > runs/D12_gates.txt 2>&1; log "$(grep BACKGROUND runs/D12_gates.txt)"
else log "dry gate FAILED -> registered run NOT started"; fi
