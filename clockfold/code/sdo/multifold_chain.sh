#!/bin/bash
# After all years are reduced: (1) combine; (2) 16-yr rotation clock-specific fold, disc + 10-deg cells; (3) ~12-yr p-mode fold
# (GOLF era, 12-min cadence, k >= 10); (4) fine grid: re-reduce every year at 2.5 deg, combine, vectorized clock-specific fold.
# Heavy steps run at nice 10 (zeus is shared with the propagation-v2 session). Criteria fixed beforehand: CONFIRMATION_CRITERIA.txt
cd ~/sdo
until grep -q "ALL_YEARS_REDUCED" multiyear.log 2>/dev/null; do sleep 120; done
L=multifold.log; log() { echo "$(date '+%F %T') $*" >> $L; }
YEARS="2010 2011 2012 2013 2014 2015 2016 2017 2018 2019 2020 2021 2022 2023 2024 2025"
log "start"
nice -n 10 python3 combine_years.py comb1700_all.npz $(for y in $YEARS; do echo red1700_$y.npz; done) >> $L 2>&1
nice -n 10 python3 combine_years.py comb1700_golf.npz 2022-02-27 $(for y in $YEARS; do echo red1700_$y.npz; done) >> $L 2>&1
log "combined"
nice -n 10 python3 -W ignore fold_fine.py comb1700_all.npz 24 > fold_multi_cells10.txt 2>&1;               log "10-deg cells (fast) done"
nice -n 10 python3 -W ignore fold_clock_multi.py comb1700_all.npz specific > fold_multi_rot_specific.txt 2>&1; log "rotation specific (disc+cells) done"
PMODE_KMIN=10 nice -n 10 python3 -W ignore fold_pmode_multi.py comb1700_golf.npz > fold_multi_pmode.txt 2>&1;  log "p-mode multi-year done"
for y in $YEARS; do nice -n 10 python3 -W ignore reduce_frames_fine.py aia1700_$y fine1700_$y.npz 24 >> $L 2>&1; done
log "fine reduction done"
nice -n 10 python3 combine_years.py combfine1700_all.npz $(for y in $YEARS; do echo fine1700_$y.npz; done) >> $L 2>&1
nice -n 10 python3 -W ignore fold_fine.py combfine1700_all.npz 32 > fold_multi_fine.txt 2>&1
log "MULTIFOLD_COMPLETE"
