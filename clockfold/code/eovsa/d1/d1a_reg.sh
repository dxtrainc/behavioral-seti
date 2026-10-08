#!/bin/bash
# D1-A registered runs: Part P (eovsa_scale_d1.py, Amendment 2) now; Part R (eovsa_scale_d1r.py, Amendment 3) after its dry run exits.
cd ~/eovsa
echo "$(date '+%F %T') D1-A gates PASSED (P: coverage 1.00, lowest rank p 3.9e-2 of 24; R/A3: calibrated null 1.10%, 0/40); registered Part P started" >> d1/d1.log
nice -n 10 ~/opt/sunpyenv/bin/python -u -W ignore eovsa_scale_d1.py y2019s/red ~/radio/red P 24 > d1/A_reg_P.txt 2>&1 &
DRYPID=$1
while kill -0 "$DRYPID" 2>/dev/null; do sleep 60; done
if ! grep -q "^DONE" d1/A_dryR_a3.txt; then echo "$(date '+%F %T') Part R dry (A3) did NOT complete; registered Part R NOT started" >> d1/d1.log; exit 1; fi
echo "$(date '+%F %T') Part R dry (A3) complete; registered Part R started" >> d1/d1.log
nice -n 10 ~/opt/sunpyenv/bin/python -u -W ignore eovsa_scale_d1r.py y2019s/red ~/radio/red R 24 > d1/A_reg_R.txt 2>&1
echo "$(date '+%F %T') registered Part R finished" >> d1/d1.log
wait
echo "$(date '+%F %T') registered Part P finished" >> d1/d1.log
