#!/bin/bash
#SBATCH -J d20fetch
#SBATCH -w zeus
#SBATCH -A science
#SBATCH -c 10
#SBATCH --mem=24000
#SBATCH --time=19:00:00
#SBATCH -o /home/dxtra/d20/logs/fetch_all_%j.log
cd ~/d20 && python3 -u d20_fetch_all.py 8
