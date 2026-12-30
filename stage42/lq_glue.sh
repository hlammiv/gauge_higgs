#!/bin/bash
#SBATCH -A quai.lq1_cpu
#SBATCH -q opp
#SBATCH -p lq1_cpu
#SBATCH -N 1
#SBATCH -n 40
#SBATCH -o stage42/%x_%j.log
# sbatch -J <name> -t <limit> glue.sh <run list>: glueball runs, 40 at a time, output to stage42
module load gcc/12.3.0; cd $SLURM_SUBMIT_DIR; date; hostname; bash xrun.sh $1 stage42 40; date; touch stage42/$SLURM_JOB_NAME.all
