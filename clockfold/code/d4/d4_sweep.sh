#!/bin/bash
# D4 period sweeps (D4_PREREG: "a period sweep as SENS_CURVES_PREREG"), each at its registered run's final threshold.
cd ~/d4; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; P="nice -n 10 $HOME/opt/sunpyenv/bin/python -u -W ignore"
sha256sum mk_fold_d4_sweep.py fold_d4_sweep.py >> D4_PREREG.sha256
echo "$(date '+%F %T') D4 period sweeps started (solo thr 2.10e-15, psp thr 2.11e-10)" >> d4.log
SWEEP_THR=2.10e-15 $P fold_d4_sweep.py ser_solo.npz runs/sweep_solo.txt --nproc 40 > runs/sweep_solo.log 2>&1 &
SWEEP_THR=2.11e-10 $P fold_d4_sweep.py ser_psp.npz runs/sweep_psp.txt --nproc 44 > runs/sweep_psp.log 2>&1 &
wait
echo "$(date '+%F %T') D4 period sweeps done" >> d4.log
