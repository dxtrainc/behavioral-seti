#!/bin/bash
# D20 rehearsal on a SYNTHETIC star table (dev/synth.py): the complete chain, with a null realisation standing in for
# the catalogue. No real chromatic index of any group is scored. Usage: rehearse.sh <name> <prep_dir>
set -e
cd ~/d20; R=dev/reh_$1; P=$2; mkdir -p $R
python3 dev/synth.py $P $R/star_synth.npz
python3 -u d20_prep.py params_K.json $P $R/star_synth.npz $R
python3 -u d20_run.py std $R 200
python3 -u d20_run.py maxt $R 1000
python3 -u d20_run.py dry $R 50
python3 -u d20_gates.py $R
python3 -u d20_run.py fakereal $R
python3 -u d20_report.py $R REHEARSAL > $R/report.out; head -12 $R/report.out
D20_FAKE=1 python3 -u d20_inject.py $R REHEARSAL
