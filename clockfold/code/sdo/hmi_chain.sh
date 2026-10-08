#!/bin/bash
# HMI magnetogram pilot (2026-09-26): 2014 hourly hmi.M_720s -> reduce (10-deg |B| cells) -> combine -> disc fold (orbital
# fit) + cell fold (geometry regressors, LOO, empirical calibration). FOLD_KMAX=300: hourly sampling, periods >= 2 h.
cd ~/sdo
log() { echo "$(date '+%F %T') $*" >> hmi_chain.log; }
until grep -q '^DONE' fetch_hmiM_2014.log; do sleep 60; done; log "download done: $(ls hmiM_2014 | wc -l) files"
nice -n 10 python3 -W ignore reduce_hmi.py hmiM_2014 redhmiM_2014.npz 16 >> hmi_chain.log 2>&1; log "reduced"
nice -n 10 python3 combine_years.py combhmiM_2014.npz redhmiM_2014.npz >> hmi_chain.log 2>&1
nice -n 10 python3 combine_mm.py combhmiM_2014_cells redhmiM_2014.npz >> hmi_chain.log 2>&1; log "combined"
FOLD_KMAX=300 nice -n 10 python3 -W ignore fold_disc16_orb.py combhmiM_2014.npz > fold_hmiM_2014_disc.txt 2>&1; log "disc fold done"
# wait for the 1700 fine-grid rerun to finish before starting another 32-worker fold
while pgrep -f "fold_fine.py combfine1700" > /dev/null; do sleep 60; done
FOLD_KMAX=300 nice -n 10 python3 -W ignore fold_fine.py combhmiM_2014_cells 32 > fold_hmiM_2014_cells.txt 2>&1; log "HMI_PILOT_COMPLETE"
