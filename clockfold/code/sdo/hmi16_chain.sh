#!/bin/bash
# HMI magnetograms, full mission (2026-09-26): 2010-2025 hourly hmi.M_720s in two download streams (forward and backward),
# reduce each year, combine, then the disc fold (orbital fit) and the 10-deg cell fold. 2014 is already downloaded.
cd ~/sdo
log() { echo "$(date '+%F %T') $*" >> hmi16_chain.log; }
fetch() { for y in "$@"; do [ "$y" = 2014 ] && continue
  nice -n 10 python3 hmi_fetch.py $y hmiM_$y 4 > fetch_hmiM_$y.log 2>&1; log "fetched $y: $(ls hmiM_$y | wc -l) files"; done; }
log "start"
fetch 2010 2011 2012 2013 2015 2016 2017 &
fetch 2025 2024 2023 2022 2021 2020 2019 2018 &
wait; log "all downloads done"
for y in $(seq 2010 2025); do
  [ -s redhmiM_$y.npz ] || nice -n 10 python3 -W ignore reduce_hmi.py hmiM_$y redhmiM_$y.npz 24 >> hmi16_chain.log 2>&1
done; log "reduced"
F=$(for y in $(seq 2010 2025); do echo redhmiM_$y.npz; done)
nice -n 10 python3 combine_years.py combhmiM_all.npz $F >> hmi16_chain.log 2>&1
nice -n 10 python3 combine_mm.py combhmiM_cells10 $F >> hmi16_chain.log 2>&1; log "combined"
FOLD_KMAX=300 FOLD_EPS=1e-4,3e-4,1e-3,3e-3 nice -n 10 python3 -W ignore fold_disc16_orb.py combhmiM_all.npz > fold_hmiM_16_disc.txt 2>&1; log "disc fold done"
FOLD_KMAX=300 FOLD_EPS=1e-3,3e-3,1e-2,3e-2 nice -n 10 python3 -W ignore fold_fine.py combhmiM_cells10 32 > fold_hmiM_16_cells.txt 2>&1; log "HMI16_COMPLETE"
