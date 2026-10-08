#!/bin/bash
# Full-year clock fold per channel: wait for the download, run a gap-filling re-fetch (it skips files
# on disk and retries hours whose listings failed), then reduce, fold on the true clocks, and calibrate
# on 100 wrong-rate clocks.
cd ~/sdo
run() {  # $1 = wave, $2 = original fetch log
  until grep -q DONE $2 2>/dev/null; do sleep 120; done
  echo "$1 download done $(date); filling gaps" >> fold_chain.log
  python3 aia_fetch.py 2014 $1 ~/sdo/aia$1_2014 3 > fetch_$1_2014_fill.log 2>&1
  tail -2 fetch_$1_2014_fill.log >> fold_chain.log
  python3 -W ignore reduce_frames.py aia$1_2014 red$1_2014.npz 24 >> fold_chain.log 2>&1
  python3 -W ignore fold_clock.py red$1_2014.npz > fold_$1_2014.txt 2>&1
  python3 -W ignore fold_clock.py red$1_2014.npz calibrate 100 > calib_$1_2014.txt 2>&1
  echo "$1 FOLD_DONE $(date)" >> fold_chain.log
}
run 171 fetch_171_2014.log
run 1700 fetch_1700_2014_full.log
echo ALL_FOLDS_DONE >> fold_chain.log
