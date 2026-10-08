#!/bin/bash
# v2 (2026-09-25): low-memory combine (combine_mm.py, cell-major memmap) for the fast cell folds; 4 clocks incl. each cell's
# local latitude rate; the fine-grid stage (step 5 onward) waits until MemAvailable >= 40 GB: measured concurrent peak ~8 GB + 30 GB headroom per the propagation-v2 session.s
# request; zeus is shared). Heavy steps at nice 10. Criteria fixed beforehand: CONFIRMATION_CRITERIA.txt
cd ~/sdo
until grep -q "ALL_YEARS_REDUCED" multiyear.log 2>/dev/null; do sleep 120; done
L=multifold.log; log() { echo "$(date '+%F %T') $*" >> $L; }
memgate() { while true; do a=$(awk '/MemAvailable/{print int($2/1048576)}' /proc/meminfo); [ "$a" -ge "$1" ] && { log "memgate ok: ${a} GB available (need $1)"; return; }; log "memgate hold: ${a} GB available, need $1"; sleep 300; done; }
YEARS="2010 2011 2012 2013 2014 2015 2016 2017 2018 2019 2020 2021 2022 2023 2024 2025"
log "start (v2)"
nice -n 10 python3 combine_mm.py comb1700_cells10 $(for y in $YEARS; do echo red1700_$y.npz; done) >> $L 2>&1
nice -n 10 python3 combine_years.py comb1700_all.npz $(for y in $YEARS; do echo red1700_$y.npz; done) >> $L 2>&1
nice -n 10 python3 combine_years.py comb1700_golf.npz 2022-02-27 $(for y in $YEARS; do echo red1700_$y.npz; done) >> $L 2>&1
log "combined"
nice -n 10 python3 -W ignore fold_fine.py comb1700_cells10 24 > fold_multi_cells10.txt 2>&1;                log "10-deg cells, 4 clocks done"
nice -n 10 python3 -W ignore fold_clock_multi.py comb1700_all.npz specific > fold_multi_rot_specific.txt 2>&1; log "rotation specific (disc+cells) done"
PMODE_KMIN=10 nice -n 10 python3 -W ignore fold_pmode_multi.py comb1700_golf.npz > fold_multi_pmode.txt 2>&1;  log "p-mode multi-year done"
memgate 40
for y in $YEARS; do memgate 40; nice -n 10 python3 -W ignore reduce_frames_fine.py aia1700_$y fine1700_$y.npz 24 >> $L 2>&1; log "fine $y reduced"; done
memgate 40
nice -n 10 python3 combine_mm.py combfine1700 $(for y in $YEARS; do echo fine1700_$y.npz; done) >> $L 2>&1
nice -n 10 python3 -W ignore fold_fine.py combfine1700 32 > fold_multi_fine.txt 2>&1
log "MULTIFOLD_COMPLETE"
