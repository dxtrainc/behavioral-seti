#!/bin/bash
#SBATCH -J d7_synth_fold3
#SBATCH -w hercules
#SBATCH --gres=gpu:a5000:1
#SBATCH -c 4
#SBATCH --mem=14G
#SBATCH --comment=D7
#SBATCH -o /home/dxtra/slurm/d7/runs/synth_fold3_%j.txt
cd /home/dxtra/slurm/d7; P=/mnt/raid5/d7/synth/prep; K=/mnt/raid5/d7/synth/keys.npz
[ -f $P/Yu.npy ] || python3 d7_mk_yu.py $P
python3 -W ignore d7_fold2.py $P $K /mnt/raid5/d7/synth/out3 --keys 0:2242 --kd 1024 --kf 64
python3 d7_analyze.py /mnt/raid5/d7/synth/out3 --truth $P/truth.json
python3 d7_masked.py /mnt/raid5/d7/synth/out3 1e-9
