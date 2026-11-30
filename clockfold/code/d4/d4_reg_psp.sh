#!/bin/bash
# D4 registered run, Solar Orbiter (its dry gate passed: null 0.97%, 0/40). Includes the registered injections.
cd ~/d4; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
echo "$(date '+%F %T') D4 registered run started: psp (fold_d4.py, alpha 0.005)" >> d4.log
nice -n 10 $HOME/opt/sunpyenv/bin/python -u -W ignore fold_d4.py ser_psp.npz runs/reg_psp.txt --nproc 24 > runs/reg_psp.log 2>&1
echo "$(date '+%F %T') D4 registered run done: psp" >> d4.log
