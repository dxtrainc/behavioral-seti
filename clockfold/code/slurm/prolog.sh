#!/bin/bash
# Slurm Prolog (root, every node, every job). On hercules only, when the job holds the A5000: pause Glimmer
# (user 2026-11-02: "pause glimmer only during the GPU runs") and the other A5000 users, cw-worker.service (system) and
# amid-stt.service (dxtra user unit) (user 2026-11-22: "pause cw-trainer and stt-worker in the prolog too"), when on the A5000.
# Only units that were active are stopped; they are listed in /run/slurm_gpu_paused_<job> for the Epilog. Always exit 0.
LOG=/var/log/slurm/glimmer_gpu.log
if [ "$(hostname -s)" = hercules ] && [ -n "$SLURM_JOB_GPUS" ]; then
  P=/run/slurm_gpu_paused_$SLURM_JOB_ID; : > $P
  # a unit is paused only when its main process is actually on the A5000 (amid-stt belongs on the A2000: user 2026-11-22)
  A5=$(nvidia-smi -i 1 --query-compute-apps=pid --format=csv,noheader 2>/dev/null | tr -d " ")
  on5() { [ -n "$1" ] && [ "$1" != 0 ] && echo "$A5" | grep -qx "$1"; }
  M=$(systemctl show -p MainPID --value cw-worker.service)
  if on5 "$M"; then systemctl stop cw-worker.service >> $LOG 2>&1 && echo "system cw-worker.service" >> $P; fi
  M=$(systemctl --user -M dxtra@ show -p MainPID --value amid-stt.service 2>/dev/null)
  if on5 "$M"; then systemctl --user -M dxtra@ stop amid-stt.service >> $LOG 2>&1 && echo "user amid-stt.service" >> $P; fi
  echo "$(date "+%F %T") job $SLURM_JOB_ID (gpus $SLURM_JOB_GPUS): paused [$(awk '{print $2}' $P | xargs)]" >> $LOG
  # /etc/slurm/glimmer_hold present = the PI has released the GPU for a period: leave Glimmer alone (a timer restores it)
  if [ ! -e /etc/slurm/glimmer_hold ]; then
    echo "$(date "+%F %T") job $SLURM_JOB_ID: stopping glimmer-gpu" >> $LOG
    systemctl stop glimmer-gpu.service >> $LOG 2>&1
  fi
  for i in $(seq 1 30); do u=$(nvidia-smi -i 1 --query-gpu=memory.used --format=csv,noheader,nounits 2>/dev/null); [ -n "$u" ] && [ "$u" -lt 3000 ] && break; sleep 5; done
  echo "$(date "+%F %T") job $SLURM_JOB_ID: A5000 memory used ${u} MiB" >> $LOG
fi
exit 0
