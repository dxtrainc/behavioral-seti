#!/bin/bash
# Slurm TaskProlog (runs as the job user before every task; "export" lines on stdout set the task environment).
# hercules: Slurm 21.08 sets CUDA_VISIBLE_DEVICES=0 for the A5000 (its position in gres.conf), but CUDA device 0 in PCI order
# is the A2000 (STT). Pin GPU jobs to the A5000 by UUID; give every other job on hercules no GPU at all.
if [ "$(hostname -s)" = hercules ]; then
  if [ -n "$SLURM_JOB_GPUS" ] || [ -n "$SLURM_STEP_GPUS" ]; then
    echo "export CUDA_DEVICE_ORDER=PCI_BUS_ID"
    echo "export CUDA_VISIBLE_DEVICES=GPU-ec089140-197f-7e1b-4bdd-a287fc0347df"
  else
    echo "export CUDA_VISIBLE_DEVICES="
  fi
fi
exit 0
