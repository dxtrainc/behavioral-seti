#!/bin/bash
# D6c dry realisation (Slurm task). Usage: sbatch ... d6c_dry.sh SEED (or as an array: SEED = SLURM_ARRAY_TASK_ID).
# titan runs the sci-venv (numpy 2.2.6 = zeus/hercules; bit-identical, runs/repro_*.txt). nice 10 so the zeus peak governor applies.
cd /home/dxtra/slurm/d6c; s=${1:-$SLURM_ARRAY_TASK_ID}; py=python3; [ "$(hostname -s)" = dxtra-titan ] && py=/home/dxtra/sci-venv/bin/python
[ "$s" != 301 ] && export D6_NOPOSCTL=1
export FOLD_KMAX=300 DRYRUN=1 D6_DRYSEED=$s OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nice -n 10 $py -W ignore d6c_cells.py combhmiV_d6b.npz ${SLURM_CPUS_PER_TASK:-20} runs/dry_s${s}_cells.npz > runs/dry_s${s}_cells.txt 2>&1
echo "$(date "+%F %T") dry seed $s on $(hostname -s): $(grep -h "D6 THRESHOLDS" runs/dry_s${s}_cells.txt | cut -c1-110)" >> /home/dxtra/d6c/d6c.log
grep -q "D6 THRESHOLDS" runs/dry_s${s}_cells.txt
