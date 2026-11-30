#!/bin/bash
# D6c chain RESUBMITTED after the Slurm 26.05.6 upgrade (2026-11-17): G1 passed and dry seeds 301-322 are done (kept); the clean upgrade
# ended the running seeds 323-327, so the G2 array restarts at 323. Same scripts (d6c_dry.sh, d6c_gate_eval.py), same seeds, same commands.
cd /home/dxtra/slurm/d6c; C="--chdir=/home/dxtra/slurm/d6c --comment=D6c"
a2=$(sbatch --parsable $C -J d6c_g2 -c 20 --mem=12G --array=323-350 -o runs/slurm_g2_%A_%a.txt d6c_dry.sh)
e2=$(sbatch --parsable $C -J d6c_g2eval -c 1 --mem=2G -w zeus --dependency=afterok:$a2 -o runs/G2.txt --wrap "python3 d6c_gate_eval.py G2")
r=$(sbatch --parsable $C -J d6c_reg -c 60 --mem=120G -w zeus --dependency=afterok:$e2 -o runs/slurm_reg_%j.txt --wrap "FOLD_KMAX=300 FOLD_EPS=0.3,1,3,10 OMP_NUM_THREADS=1 nice -n 10 python3 -W ignore d6c_cells.py combhmiV_d6b.npz 60 runs/reg_cells.npz > runs/reg_cells.txt 2>&1 && echo \$(date \"+%F %T\") registered run done >> /home/dxtra/d6c/d6c.log")
e3=$(sbatch --parsable $C -J d6c_g3eval -c 1 --mem=2G -w zeus --dependency=afterok:$r -o runs/G3.txt --wrap "python3 d6c_gate_eval.py G3")
echo "$(date "+%F %T") CHAIN RESUBMITTED (Slurm 26.05.6): G2 array $a2 (seeds 323-350) -> eval $e2 -> registered $r -> G3 $e3" | tee -a /home/dxtra/d6c/d6c.log
