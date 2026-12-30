#!/bin/bash
#SBATCH -A quai.lq1_cpu
#SBATCH -q opp
#SBATCH -p lq1_cpu
#SBATCH -N 1
#SBATCH -n 40
#SBATCH -t 07:55:00
#SBATCH -o stage44/log/%x_%j.log
# sbatch pool.sh: 40 workers of scripts/pool.py on stage44/pool.jobs; any number of these jobs can run together or one after the other
module load gcc/12.3.0; cd $SLURM_SUBMIT_DIR; python3 scripts/pool.py stage44/pool.jobs
