#!/bin/bash
# D18 sealing: runs once, after download D1 and census C0 are verified complete. Builds D18_PREREG.txt from the draft
# plus the sealing record, records checksums of the text, parameters, membership lists and code, makes them read-only.
set -e
cd ~/d18
[ -f D18_PREREG.txt ] && { echo "already sealed"; exit 0; }
F=logs/fetch_393.log   # job 374 hit its 24 h limit at cell 744; job 393 finished the remaining cells
grep -q "ALL CELLS DONE" $F || { echo "download not complete"; exit 2; }
if grep -q FAILED logs/fetch_374.log $F; then echo "download has failed cells"; exit 2; fi
grep -q "CENSUS DONE" census/C0_REPORT.txt 2>/dev/null || grep -q "CENSUS DONE" logs/census_*.log || { echo "census not complete"; exit 2; }
python3 - <<PY
import re,sys
t=open("census/C0_REPORT.txt").read()
m=re.search(r"rows read (\d+) rows expected (\d+) duplicates (\d+)",t)
assert m and m.group(1)==m.group(2) and m.group(3)=="0", "census row check failed"
d=open("D18_PREREG_DRAFT.txt").read()
d=d.replace("DRAFT v2 - NOT SEALED - NOT APPROVED. PRE-REGISTRATION:","SEALED 2026-12-06 under the PI's authorisation of 2026-12-05 (see SEALING RECORD at the end, which governs). PRE-REGISTRATION:",1)
s=open("SEAL_RECORD.txt").read()
s+="CENSUS AT SEALING: rows read %s = rows expected; census report and parameter files checksummed in D18_PREREG.sha256.\n"%m.group(1)
open("D18_PREREG.txt","w").write(d+s)
PY
sha256sum D18_PREREG.txt params_A.json params_B.json params_GS.json d3/d3_members.npz census/C0_REPORT.txt census/c0_stars.npz > D18_PREREG.sha256
sha256sum d18_prep.py d18_run.py d18_balance.py d18_gates.py d18_report.py d18_inject.py d18_pass.sh d18_census.py > d18_code.sha256
chmod 444 D18_PREREG.txt D18_PREREG.sha256 d18_code.sha256 params_A.json params_B.json params_GS.json d18_prep.py d18_run.py d18_balance.py d18_gates.py d18_report.py d18_inject.py
echo "$(date '+%Y-%m-%d %H:%M %Z') D18 SEALED: D18_PREREG.txt sha256 $(sha256sum D18_PREREG.txt | cut -c1-16)...; code checksums in d18_code.sha256. No group statistic of the real catalogue computed before this line." >> ~/TEST_QUEUE.txt
echo SEALED
