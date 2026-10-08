#!/bin/bash
# p-mode clock, January 2014, AIA 1700 at 2 min: reduce -> fold on the GOLF-measured phase -> calibrate on wrong clocks.
cd ~/sdo
until grep -q DONE fetch_1700_2min.log 2>/dev/null; do sleep 120; done
echo "2-min download done $(date)" >> pmode_chain.log
python3 -W ignore reduce_frames.py aia1700_2min_201401 red1700_2min_201401.npz 24 >> pmode_chain.log 2>&1
python3 -W ignore fold_pmode.py red1700_2min_201401.npz > pmode_1700_201401.txt 2>&1
python3 -W ignore fold_pmode.py red1700_2min_201401.npz calibrate 20 > pmode_calib_1700_201401.txt 2>&1
echo "PMODE_DONE $(date)" >> pmode_chain.log
