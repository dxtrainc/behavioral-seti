#!/bin/bash
#SBATCH -J d7_pmtest
#SBATCH -w hercules
#SBATCH --gres=gpu:a5000:1
#SBATCH -c 4
#SBATCH --mem=15G
#SBATCH --comment=D7
#SBATCH -o /home/dxtra/slurm/d7/runs/pm_test_%j.txt
cd /home/dxtra/slurm/d7; P=/mnt/raid5/d7/synth4y/prep; K=/mnt/raid5/d7/synth4y/keys.npz; O=/mnt/raid5/d7/synth4y/out_pm_test
INJ=$(python3 -c "
import numpy as np; z = np.load(\"$K\"); u = np.load(\"$P/used.npy\"); W = z[\"W\"]
print(\";\".join(f\"{k},4,{snr / np.linalg.norm(W[k][u]):.6g},{s}\" for k, snr, s in ((22600, 0.01, 1), (22700, 0.005, 2))))")
echo "inj $INJ"; rm -rf $O
python3 -W ignore d7_pmode.py $P $K $O --keys 22528:23040 --kread 512 --kf 8 --inj "$INJ"
python3 d7_pm_analyze.py $O --inj "$INJ"
