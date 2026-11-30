#!/bin/bash
# D16: gate first; injections only if the gate passes.
cd ~/d16; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 D16_NPROC=14
P="nice -n 10 python3 d16.py"
echo "$(date '+%F %T') chain start" >> d16.log
$P gate > runs/gate.log 2>&1; echo "$(date '+%F %T') gate done" >> d16.log
if grep -q "GATE: .*-> PASSED" runs/gate.txt; then
  echo "$(date '+%F %T') gate PASSED -> injections" >> d16.log
  $P inject > runs/inj.log 2>&1; echo "$(date '+%F %T') injections done" >> d16.log
else
  echo "$(date '+%F %T') gate FAILED -> injections HELD" >> d16.log
fi
echo "$(date '+%F %T') D16_CHAIN_DONE" >> d16.log
