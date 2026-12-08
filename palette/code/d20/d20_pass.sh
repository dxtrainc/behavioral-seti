#!/bin/bash
# D20 pass driver. Usage: d20_pass.sh <label> <prep_dir>
#   K  ~/d20/geom/K     the registered primary pass (gold stars with G < 15, groups rebuilt on that sample)
#   KB ~/d18/prep/B     leads only (all D18 pass-B gold stars, the D18 groups)
# Refuses to touch the real values unless the sealed text and the code match their recorded checksums, the download is
# complete and the gates pass.
set -e
cd ~/d20
LABEL=$1; PREPD=$2; RUND=runs/$LABEL
sha256sum -c D20_PREREG.sha256 || { echo NOT SEALED; exit 4; }
sha256sum -c d20_code.sha256 || { echo CODE CHANGED; exit 4; }
grep -q "ALL FILES DONE" logs/fetch_all_*.log || { echo "download incomplete"; exit 4; }
mkdir -p $RUND
if [ ! -f star_table.npz ]; then python3 -u d20_star.py parts star_table.npz; sha256sum star_table.npz > star_table.sha256; fi
sha256sum -c star_table.sha256 || { echo "star table changed"; exit 4; }
python3 -u d20_prep.py params_K.json $PREPD star_table.npz $RUND 2>> $RUND/stderr.log
touch $RUND/SEALED_OK
python3 -u d20_run.py std $RUND 200 2>> $RUND/stderr.log
python3 -u d20_run.py maxt $RUND 1000 2>> $RUND/stderr.log
python3 -u d20_run.py dry $RUND 50 2>> $RUND/stderr.log
python3 -u d20_gates.py $RUND
if [ ! -f $RUND/GATES_OK ]; then echo "GATES FAILED: real values not scored"; exit 3; fi
python3 -u d20_run.py real $RUND 2>> $RUND/stderr.log
python3 -u d20_report.py $RUND $LABEL 2>> $RUND/stderr.log
python3 -u d20_inject.py $RUND $LABEL 2>> $RUND/stderr.log
echo "PASS $LABEL DONE"
