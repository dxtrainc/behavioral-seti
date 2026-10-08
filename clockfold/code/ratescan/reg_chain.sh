#!/bin/bash
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2; P="nice -n 10 /home/dxtra/opt/sunpyenv/bin/python -W ignore /home/dxtra/blind/rate_scan_a1.py"
cd ~/ratescan
for ds in aia16 hmi16 norp:0 norp:1 norp:2 norp:3; do n=${ds/:/}; ( $P $ds reg_$n.npz > reg_$n.log 2>&1; echo "$(date "+%F %T") $ds registered done" >> reg_chain.log ) & done; wait; echo REG_DONE >> reg_chain.log
