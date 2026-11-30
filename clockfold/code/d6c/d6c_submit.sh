#!/bin/bash
# D6c gate chain on Slurm (D6c_PREREG): G1 -> eval -> G2 array 302-350 -> eval -> registered run (zeus) -> G3. afterok = a failed gate stops all later jobs.
cd /home/dxtra/slurm/d6c; C="--chdir=/home/dxtra/slurm/d6c"
j1=$(sbatch --parsable $C -J d6c_g1 -c 20 --mem=12G -o runs/slurm_g1_%j.txt d6c_dry.sh 301)
e1=$(sbatch --parsable $C -J d6c_g1eval -c 1 --mem=2G -w zeus --dependency=afterok:$j1 -o runs/G1.txt --wrap "python3 d6c_gate_eval.py G1")
a2=$(sbatch --parsable $C -J d6c_g2 -c 20 --mem=12G --array=302-350 --dependency=afterok:$e1 -o runs/slurm_g2_%A_%a.txt d6c_dry.sh)
e2=$(sbatch --parsable $C -J d6c_g2eval -c 1 --mem=2G -w zeus --dependency=afterok:$a2 -o runs/G2.txt --wrap "python3 d6c_gate_eval.py G2")
r=$(sbatch --parsable $C -J d6c_reg -c 60 --mem=120G -w zeus --dependency=afterok:$e2 -o runs/slurm_reg_%j.txt --wrap "FOLD_KMAX=300 FOLD_EPS=0.3,1,3,10 OMP_NUM_THREADS=1 nice -n 10 python3 -W ignore d6c_cells.py combhmiV_d6b.npz 60 runs/reg_cells.npz > runs/reg_cells.txt 2>&1 && echo \$(date '+%F %T') registered run done >> /home/dxtra/d6c/d6c.log")
e3=$(sbatch --parsable $C -J d6c_g3eval -c 1 --mem=2G -w zeus --dependency=afterok:$r -o runs/G3.txt --wrap "python3 d6c_gate_eval.py G3")
echo "$(date "+%F %T") CHAIN submitted: G1 $j1 -> eval $e1 -> G2 array $a2 -> eval $e2 -> registered $r -> G3 $e3" | tee -a /home/dxtra/d6c/d6c.log
