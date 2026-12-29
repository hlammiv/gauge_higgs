#!/bin/bash
#SBATCH -A quai.lq1_cpu
#SBATCH -q opp
#SBATCH -p lq1_cpu
#SBATCH -N 1
#SBATCH -n 40
#SBATCH -t 08:00:00
#SBATCH -o stage40/%x_%j.log
# sbatch -J <name> run.sh <jobs file> <out folder>: 40 single-core jobs at a time, finished ones (.done) are skipped
module load gcc/12.3.0; cd $SLURM_SUBMIT_DIR; date; hostname; bash xrun.sh $1 $2 40; date
