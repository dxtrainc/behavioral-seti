#!/bin/bash
# D4 data: PSP FIELDS RFS L3 (HFR, LFR) and Solar Orbiter RPW L3 (TNR, HFR survey flux) from SPDF. Resumable (-N), polite.
cd ~/d4; L=~/d4/fetch.log; log() { echo "$(date "+%F %T") $*" >> $L; }
B=https://spdf.gsfc.nasa.gov/pub/data
get() { wget -q -r -np -nH --cut-dirs=3 -N -A "*.cdf" --wait=0.3 --random-wait -e robots=off "$B/$1/" -P ~/d4/raw >> ~/d4/wget_$2.log 2>&1; log "$2 done ($(find ~/d4/raw -path "*$3*" -name "*.cdf" | wc -l) files)"; }
log start
get psp/fields/l3/rfs_hfr psp_hfr rfs_hfr &
get psp/fields/l3/rfs_lfr psp_lfr rfs_lfr &
get solar-orbiter/rpw/science/l3/tnr-surv-flux solo_tnr tnr-surv &
get solar-orbiter/rpw/science/l3/hfr-surv-flux solo_hfr hfr-surv &
wait; log FETCH_D4_DONE
