#!/bin/bash
# D19 pass driver. Usage: d19_pass.sh <tars> <params.json> <label> <nproc>
# Refuses to touch the real catalogue unless the sealed text and the code match their checksums and the gates pass.
set -e
cd ~/d19
TAG=$1; PARAMS=$2; LABEL=$3; NP=${4:-60}
PREPD=prep/$LABEL; RUND=runs/$LABEL
sha256sum -c D19_PREREG.sha256 || { echo NOT SEALED; exit 4; }
sha256sum -c d19_code.sha256 || { echo CODE CHANGED; exit 4; }
mkdir -p $RUND
python3 -u d19_prep.py $PARAMS $TAG ~/d18/census $PREPD 2>> $RUND/stderr.log
touch $RUND/SEALED_OK
python3 -u d19_run.py std $PREPD $RUND $NP 200 2>> $RUND/stderr.log
python3 -u d19_run.py maxt $PREPD $RUND $NP 1000 2>> $RUND/stderr.log
python3 -u d19_run.py dry $PREPD $RUND $NP 50 2>> $RUND/stderr.log
python3 -u d19_gates.py $RUND
if [ ! -f $RUND/GATES_OK ]; then echo "GATES FAILED: real catalogue not scored"; exit 3; fi
python3 -u d19_run.py real $PREPD $RUND 1 2>> $RUND/stderr.log
python3 -u d19_report.py $PREPD $RUND $LABEL 2>> $RUND/stderr.log
python3 -u d19_inject.py $PREPD $RUND $LABEL 2>> $RUND/stderr.log
if [ "$LABEL" = T ]; then python3 -u d19_sec.py $PREPD runs/${LABEL}_S $NP 2>> $RUND/stderr.log; fi
echo "PASS $LABEL DONE"
