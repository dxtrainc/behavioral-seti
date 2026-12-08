#!/bin/bash
# D20 sealing: runs once. Records checksums of the text, parameters, geometry and code and makes them read-only.
set -e
cd ~/d20
[ -f D20_PREREG.sha256 ] && { echo "already sealed"; exit 0; }
[ -f star_table.npz ] && { echo "a star table already exists"; exit 2; }
[ -d runs ] && [ -n "$(ls runs)" ] && { echo "runs/ is not empty"; exit 2; }
sha256sum D20_PREREG.txt params_K.json params_geom_K.json geom/K/prep.npz geom/K/PREP_REPORT.txt /home/dxtra/d18/prep/B/prep.npz ext/_data_file_sizes.txt FEASIBILITY.txt > D20_PREREG.sha256
sha256sum d20_fetch_all.py nopandas.py d20_star.py d20_geom.py d20_prep.py d20_run.py d20_balance.py d20_gates.py d20_report.py d20_inject.py d20_pass.sh > d20_code.sha256
chmod 444 D20_PREREG.txt D20_PREREG.sha256 d20_code.sha256 params_K.json params_geom_K.json geom/K/prep.npz d20_star.py d20_geom.py d20_prep.py d20_run.py d20_balance.py d20_gates.py d20_report.py d20_inject.py d20_pass.sh
echo "$(date '+%Y-%m-%d %H:%M %Z') D20 SEALED: D20_PREREG.txt sha256 $(sha256sum D20_PREREG.txt | cut -c1-16)...; code checksums in d20_code.sha256. Download job 416 still running; no one-star table of the full sample and no group statistic of real chromatic indices exists before this line. NOT AUTHORISED TO RUN: waits for the PI." >> ~/TEST_QUEUE.txt
echo SEALED
