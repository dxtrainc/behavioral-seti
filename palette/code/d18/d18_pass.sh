#!/bin/bash
# D18 pass driver. Usage: d18_pass.sh <gold|gs> <params.json> <label> <nproc>
# Refuses to touch the real catalogue unless the sealed text and the code match their recorded checksums and the gates pass.
set -e
cd ~/d18
TAG=$1; PARAMS=$2; LABEL=$3; NP=${4:-40}
PREPD=prep/$LABEL; RUND=runs/$LABEL
mkdir -p $RUND
sha256sum -c D18_PREREG.sha256 || { echo NOT SEALED; exit 4; }
sha256sum -c d18_code.sha256 || { echo CODE CHANGED; exit 4; }
if [ "$TAG" != gold ] || grep -q "require_d2.: true" $PARAMS; then for L in logs/fetch2_377.log logs/fetch2b_390.log; do grep -q "ALL CELLS DONE" $L || { echo D2 incomplete; exit 4; }; done; fi
python3 -u d18_prep.py $PARAMS $TAG census $PREPD 2>> $RUND/stderr.log
touch $RUND/SEALED_OK
python3 -u d18_run.py std $PREPD $RUND $NP 200 2>> $RUND/stderr.log
python3 -u d18_run.py maxt $PREPD $RUND $NP 1000 2>> $RUND/stderr.log
python3 -u d18_run.py dry $PREPD $RUND $NP 50 2>> $RUND/stderr.log
python3 -u d18_gates.py $RUND
if [ ! -f $RUND/GATES_OK ]; then echo "GATES FAILED: real catalogue not scored"; exit 3; fi
python3 -u d18_run.py real $PREPD $RUND 1 2>> $RUND/stderr.log
python3 -u d18_report.py $PREPD $RUND $LABEL 2>> $RUND/stderr.log
python3 -u d18_inject.py $PREPD $RUND $LABEL 2>> $RUND/stderr.log
echo "PASS $LABEL DONE"
