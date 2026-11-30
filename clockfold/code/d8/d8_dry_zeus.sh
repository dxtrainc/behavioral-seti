#!/bin/bash
# D8 DRY RUN, zeus share: parts 0-3 of 5 (21 workers each); titan runs part 4. One BLAS thread per worker.
cd ~/d8; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
echo "$(date '+%F %T') D8 dry run started on zeus (parts 0-3 of 5)" >> d8.log
for p in 0 1 2 3; do nice -n 10 $HOME/opt/sunpyenv/bin/python -u -W ignore fold_d8.py d8_series.npz runs/dry $p 5 21 --dry > runs/dry_part$p.log 2>&1 & done; wait
echo "$(date '+%F %T') D8 dry run zeus parts done" >> d8.log
