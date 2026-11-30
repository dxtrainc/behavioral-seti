#!/bin/bash
# D4 clock-free reduction of all four products (two at a time; one BLAS thread per worker).
cd ~/d4; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; P="nice -n 10 $HOME/opt/sunpyenv/bin/python -u -W ignore"
echo "$(date '+%F %T') D4 reduction started" >> d4.log
$P reduce_d4.py psp_fld_l3_rfs_lfr 12 > red/lfr.txt 2>&1 & $P reduce_d4.py solo_l3_rpw-tnr-surv 12 > red/tnr.txt 2>&1 & wait
$P reduce_d4.py psp_fld_l3_rfs_hfr 12 > red/hfr.txt 2>&1 & $P reduce_d4.py solo_l3_rpw-hfr-surv 12 > red/shfr.txt 2>&1 & wait
echo "$(date '+%F %T') D4 reduction done" >> d4.log
