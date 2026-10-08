#!/bin/bash
# clock-specific rotation folds: 171 now (reduced data exists), 1700 after its standard fold completes
cd ~/sdo
python3 -W ignore fold_clock_specific.py red171_2014.npz specific > fold_171_2014_specific.txt 2>&1
until grep -q "1700 FOLD_DONE" fold_chain.log 2>/dev/null; do sleep 120; done
python3 -W ignore fold_clock_specific.py red1700_2014.npz specific > fold_1700_2014_specific.txt 2>&1
echo "SPECIFIC_DONE $(date)" >> fold_chain.log
