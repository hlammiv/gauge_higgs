#!/bin/bash
#SBATCH -A quai.lq1_cpu
#SBATCH -q opp
#SBATCH -p lq1_cpu
#SBATCH -N 1
#SBATCH -n 40
#SBATCH -t 08:00:00
#SBATCH -o stage40/%x_%j.log
module load gcc/12.3.0; cd $SLURM_SUBMIT_DIR; date; hostname; bash xrun.sh p40_mix38.jobs stage38 28 & bash xrun.sh p40_mix39.jobs stage39 12 & wait; date
