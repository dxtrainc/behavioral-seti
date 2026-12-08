#!/bin/bash
#SBATCH -J d20run
#SBATCH -w zeus
#SBATCH -A science
#SBATCH -c 8
#SBATCH --mem=64000
#SBATCH --time=04:00:00
#SBATCH -o /home/dxtra/d20/logs/run_all_%j.log
cd ~/d20
echo "$(date "+%Y-%m-%d %H:%M %Z") D20 RUN START (PI instruction 2026-12-07: run it when the download finishes), job $SLURM_JOB_ID" >> ~/TEST_QUEUE.txt
bash d20_pass.sh K ~/d20/geom/K && bash d20_pass.sh KB ~/d18/prep/B
echo "$(date "+%Y-%m-%d %H:%M %Z") D20 RUN END exit $? (job $SLURM_JOB_ID); results ~/d20/runs/K, runs/KB" >> ~/TEST_QUEUE.txt
