#!/bin/bash
# zeus: copy finished hercules D6b dry seeds (232..250) into ~/d6b/runs, replacing the placeholders; exits when all 19 are in.
cd ~/d6b; L=~/d6b/d6b.log
while true; do
  left=0
  for s in $(seq 232 250); do
    [ -s runs/dry_s${s}_cells.npz ] && continue
    if sshpass -p <password> ssh -o ConnectTimeout=20 dxtra@<lan-host> "test -f /mnt/raid5/d6b/runs/dry_s${s}_cells.done" < /dev/null; then
      sshpass -p <password> scp -q dxtra@<lan-host>:/mnt/raid5/d6b/runs/dry_s${s}_cells.{npz,txt} runs/ \
        && echo "$(date "+%F %T") dry seed $s (hercules): $(grep -h "D6 THRESHOLDS" runs/dry_s${s}_cells.txt | cut -c1-90)" >> $L
    fi
    [ -s runs/dry_s${s}_cells.npz ] || left=$((left+1))
  done
  [ $left -eq 0 ] && { echo "$(date "+%F %T") puller: all 19 hercules seeds copied" >> $L; exit 0; }
  sleep 600
done
