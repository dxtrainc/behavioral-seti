#!/bin/bash
# D7 data: SDO/EVE level 2B daily EVS (spectra) + EVL (lines) files, 2010..2026, from LASP; 4 years in parallel.
cd ~/d7 && mkdir -p data && cd data
B=https://lasp.colorado.edu/eve/data_access/eve_data/products/level2b
seq 2010 2026 | xargs -P 4 -I{} sh -c "wget -q -r -np -nH --cut-dirs=5 -e robots=off -A 'EVS_L2B_*.fit.gz,EVL_L2B_*.fit.gz,*README*.pdf' -R 'index.html*' $B/{}/ ; echo {} done >> ../fetch.log"
cd ~/d7 && find data -name "*.fit.gz" | wc -l > fetch_count.txt; du -sh data >> fetch_count.txt; echo "ALL DONE $(date)" >> fetch.log
