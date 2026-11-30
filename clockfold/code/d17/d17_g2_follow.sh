#!/bin/bash
# D17 G2 rebalance (2026-10-30): when lane 2 (seeds 39-50) finishes, run seeds 37-38 on its cores (lane 1 skips their placeholders).
cd ~/d17; L=~/d17/d17.log
until grep -q "G2 lane 39-50 done" $L; do sleep 300; done
for s in 37 38; do head -c 11 runs/b1_dry_s$s.npz | grep -q placeholder && rm -f runs/b1_dry_s$s.npz; done
./d17_g2.sh 37 38 28 python3
