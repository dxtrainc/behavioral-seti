#!/bin/bash
# D9 registered runs + injections (gates: runs/dry_A.txt, runs/dry_B.txt with Amendments 3-4).
cd ~/d9; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 D9_NPROC=14
P="nice -n 10 /home/dxtra/opt/sunpyenv/bin/python -W ignore d9.py"
echo "$(date '+%F %T') registered chain start" >> d9.log
$P B > runs/reg_B.log 2>&1; echo "$(date '+%F %T') registered B done" >> d9.log
$P A > runs/reg_A.log 2>&1; echo "$(date '+%F %T') registered A done" >> d9.log
$P B --inject > runs/inj_B.log 2>&1; echo "$(date '+%F %T') injections B done" >> d9.log
$P A --inject > runs/inj_A.log 2>&1; echo "$(date '+%F %T') injections A done" >> d9.log
echo "$(date '+%F %T') D9_REG_CHAIN_DONE" >> d9.log
