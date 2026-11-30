#!/bin/bash
#SBATCH -J d7_synth4
#SBATCH -w hercules
#SBATCH --gres=gpu:a5000:1
#SBATCH -c 4
#SBATCH --mem=14G
#SBATCH --comment=D7
#SBATCH -o /home/dxtra/slurm/d7/runs/synth4_%j.txt
cd /home/dxtra/slurm/d7; P=/mnt/raid5/d7/synth2/prep; K=/mnt/raid5/d7/synth2/keys.npz
mkdir -p /mnt/raid5/d7/synth2; [ -f $P/truth.json ] || python3 -W ignore d7_synth.py $P $K 365 200
[ -f $P/Yu.npy ] || python3 d7_mk_yu.py $P
python3 -W ignore d7_fold2.py $P $K /mnt/raid5/d7/synth2/out --keys 0:2242 --kd 1024 --kf 64
python3 d7_masked.py /mnt/raid5/d7/synth2/out 1e-9
