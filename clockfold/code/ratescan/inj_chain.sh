#!/bin/bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; P="nice -n 10 /home/dxtra/opt/sunpyenv/bin/python -W ignore /home/dxtra/blind/rate_inject.py"
cd ~/ratescan
for ds in aia16 hmi16 norp:0 norp:1 norp:2 norp:3; do n=${ds/:/}; ( $P $ds 8 > sens_$n.txt 2>&1; echo "$(date "+%F %T") $ds sens done" >> inj_chain.log ) & done; wait; echo INJ_DONE >> inj_chain.log
