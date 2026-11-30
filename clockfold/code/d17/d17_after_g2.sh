#!/bin/bash
# D17 Part B after G2 (2026-11-01): G2 evaluation -> registered B1 -> G3 b1 (aggregate only) -> B2 scrambled copies (1,000) ->
# B2 true scan -> G3 b2 -> injections (B1, B2). Results beyond the gate lines are NOT logged here; they are read after G3.
cd ~/d17; L=~/d17/d17.log; log() { echo "$(date "+%F %T") [after-G2] $*" >> $L; }
nreal() { for f in runs/b1_dry_s*.npz; do head -c 11 $f | grep -q placeholder || echo x; done | wc -l; }
until [ "$(nreal)" -ge 50 ] && ! pgrep -f "python3 -W ignore d17b.py" > /dev/null; do sleep 120; done
python3 d17_gate_eval.py G2 > runs/G2.txt 2>&1; r=$?; log "$(head -1 runs/G2.txt)"
[ $r -ne 0 ] && { log "G2 FAILED: chain stopped"; exit 1; }
nice -n 10 python3 -W ignore d17b.py runs/b1_reg.npz 80 > runs/b1_reg.txt 2>&1; log "registered B1 run done"
python3 d17_g3.py b1 > runs/G3_b1.txt 2>&1; log "$(cat runs/G3_b1.txt)"
mkdir -p runs/b2_copies
seq 0 999 | xargs -P 20 -I{} sh -c 'f=runs/b2_copies/c$(printf %03d {}).npz; [ -s $f ] || nice -n 10 python3 -W ignore d17b2.py $f --copy {} > /dev/null 2>&1'
log "B2 scrambled copies done: $(ls runs/b2_copies/*.npz | wc -l)"
nice -n 10 python3 -W ignore d17b2.py runs/b2_true.npz > runs/b2_true.txt 2>&1; log "B2 true scan done"
python3 d17_g3.py b2 > runs/G3_b2.txt 2>&1; log "$(cat runs/G3_b2.txt)"
nice -n 10 python3 -W ignore d17_inj.py b1 runs/inj_b1.npy 24 > runs/inj_b1.txt 2>&1; log "B1 injections done"
nice -n 10 python3 -W ignore d17_inj.py b2 runs/inj_b2.npy 20 > runs/inj_b2.txt 2>&1; log "B2 injections done"
log "D17 PART B CHAIN DONE"
