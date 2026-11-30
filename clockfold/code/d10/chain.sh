#!/bin/bash
# D10: dry run (gate) -> registered run -> injections. Registered only if the dry gate passes.
cd ~/d10; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 D10_NPROC=14
P="nice -n 10 python3 d10.py"
echo "$(date '+%F %T') chain start" >> d10.log
$P dry > runs/dry.log 2>&1; echo "$(date '+%F %T') dry done" >> d10.log
if grep -q "DRY GATE (tests): PASSED" runs/dry.txt; then
  echo "$(date '+%F %T') dry gate PASSED -> registered" >> d10.log
  $P reg > runs/reg.log 2>&1; echo "$(date '+%F %T') registered done" >> d10.log
  $P inject > runs/inj.log 2>&1; echo "$(date '+%F %T') injections done" >> d10.log
else
  echo "$(date '+%F %T') dry gate FAILED -> registered run HELD" >> d10.log
fi
echo "$(date '+%F %T') D10_CHAIN_DONE" >> d10.log
