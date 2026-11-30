#!/bin/bash
#SBATCH -J d7_f16test
#SBATCH -w hercules
#SBATCH --gres=gpu:a5000:1
#SBATCH -c 4
#SBATCH --mem=15G
#SBATCH --comment=D7
#SBATCH -o /home/dxtra/slurm/d7/runs/f16_test_%j.txt
cd /home/dxtra/slurm/d7
