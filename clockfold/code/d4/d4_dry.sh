#!/bin/bash
# D4 dry runs (gate): fold_d4.py --dry on each spacecraft, in parallel; one BLAS thread per worker.
cd ~/d4; mkdir -p runs; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
P="nice -n 10 $HOME/opt/sunpyenv/bin/python -u -W ignore"
sha256sum prep_d4.py mk_fold_d4.py fold_d4.py ser_psp.npz ser_solo.npz >> D4_PREREG.sha256
echo "$(date '+%F %T') D4 dry runs started (psp, solo)" >> d4.log
$P fold_d4.py ser_psp.npz runs/dry_psp.txt --dry --nproc 24 > runs/dry_psp.log 2>&1 &
$P fold_d4.py ser_solo.npz runs/dry_solo.txt --dry --nproc 24 > runs/dry_solo.log 2>&1 &
wait
echo "$(date '+%F %T') D4 dry runs done" >> d4.log
