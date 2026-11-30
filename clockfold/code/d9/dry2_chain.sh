#!/bin/bash
# D9 after Amendment 5: re-prep (XRS from the older record only), fresh Part A dry run; if its gate passes, the
# registered chain (reg_chain.sh) starts automatically; if it fails, nothing registered runs.
cd ~/d9; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 D9_NPROC=14
P="nice -n 10 /home/dxtra/opt/sunpyenv/bin/python -W ignore d9.py"
echo "$(date '+%F %T') Amendment 5: re-prep + fresh Part A dry run" >> d9.log
mkdir -p runs/dry1_before_amend5 && mv runs/dry_A.txt runs/dry_A.log runs/dry1_before_amend5/ 2>/dev/null
$P prep > runs/prep2.log 2>&1
$P A --dry > runs/dry_A.log 2>&1; echo "$(date '+%F %T') dry A (Amendment 5) done" >> d9.log
if grep -q "DRY GATE: .*-> PASSED" runs/dry_A.txt; then
  echo "$(date '+%F %T') Part A dry gate PASSED -> registered chain" >> d9.log; ./reg_chain.sh
else
  echo "$(date '+%F %T') Part A dry gate FAILED again -> registered run HELD" >> d9.log
fi
echo "$(date '+%F %T') D9_DRY2_CHAIN_DONE" >> d9.log
