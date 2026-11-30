#!/bin/bash
# D9 dry runs (D9_PREREG.txt + Amendments 1-2). The registered runs are started separately, only after both gates pass.
cd ~/d9; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 D9_NPROC=14
P="nice -n 10 /home/dxtra/opt/sunpyenv/bin/python -W ignore d9.py"
echo "$(date '+%F %T') dry chain start" >> d9.log
$P B --dry > runs/dry_B.log 2>&1; echo "$(date '+%F %T') dry B done" >> d9.log
$P A --dry > runs/dry_A.log 2>&1; echo "$(date '+%F %T') dry A done" >> d9.log
echo "$(date '+%F %T') D9_DRY_CHAIN_DONE" >> d9.log
