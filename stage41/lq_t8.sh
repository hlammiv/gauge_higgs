#!/bin/bash
#SBATCH -A quai.lq1_cpu
#SBATCH -q opp
#SBATCH -p lq1_cpu
#SBATCH -N 1
#SBATCH -n 40
#SBATCH -t 07:50:00
#SBATCH -o stage41/%x_%j.log
# sbatch -J <name> t8.sh <seed list> <run list>: small deconfined lattices first, the runs that need them wait; output to stage41
module load gcc/12.3.0; cd $SLURM_SUBMIT_DIR; date; hostname; mkdir -p stage42; bash xrun.sh $1 stage41 4 & bash xrun.sh $2 stage41 40; wait; date; touch stage41/$SLURM_JOB_NAME.all
