#!/bin/bash
# D9 Part B registered run + injections only (its dry gate passed under Amendments 3-4). Part A stays HELD.
cd ~/d9; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 D9_NPROC=14
P="nice -n 10 /home/dxtra/opt/sunpyenv/bin/python -W ignore d9.py"
echo "$(date '+%F %T') Part A gate failed twice -> HELD; Part B registered run (gate passed) starts" >> d9.log
$P B > runs/reg_B.log 2>&1; echo "$(date '+%F %T') registered B done" >> d9.log
$P B --inject > runs/inj_B.log 2>&1; echo "$(date '+%F %T') injections B done" >> d9.log
echo "$(date '+%F %T') D9_REGB_DONE" >> d9.log
