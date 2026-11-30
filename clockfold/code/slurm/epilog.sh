#!/bin/bash
# Slurm Epilog (root, every node, every job). On hercules, after a job that held the A5000: restart the units the Prolog
# paused (listed in /run/slurm_gpu_paused_<job>; first, they are small), then restore Glimmer and health-check it (as d17a_gpurun.sh). Always exit 0.
LOG=/var/log/slurm/glimmer_gpu.log
if [ "$(hostname -s)" = hercules ] && [ -n "$SLURM_JOB_GPUS" ]; then
  P=/run/slurm_gpu_paused_$SLURM_JOB_ID
  if [ -f $P ]; then
    while read kind unit; do
      if [ "$kind" = user ]; then systemctl --user -M dxtra@ start $unit >> $LOG 2>&1; else systemctl start $unit >> $LOG 2>&1; fi
    done < $P
    echo "$(date "+%F %T") job $SLURM_JOB_ID: restarted [$(awk '{print $2}' $P | xargs)]" >> $LOG; rm -f $P
  fi
  # /etc/slurm/glimmer_hold present = the PI has released the GPU for a period: leave Glimmer alone (a timer restores it)
  if [ ! -e /etc/slurm/glimmer_hold ]; then
    echo "$(date "+%F %T") job $SLURM_JOB_ID ended: starting glimmer-gpu" >> $LOG
    systemctl start glimmer-gpu.service >> $LOG 2>&1
    c=000; for i in $(seq 1 20); do c=$(curl -s -m 5 -o /dev/null -w "%{http_code}" http://127.0.0.1:18081/health); [ "$c" = 200 ] && break; sleep 30; done
    echo "$(date "+%F %T") job $SLURM_JOB_ID: glimmer health HTTP $c" >> $LOG
  fi
fi
exit 0
