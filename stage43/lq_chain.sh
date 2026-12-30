#!/bin/bash
#SBATCH -A quai.lq1_cpu
#SBATCH -q opp
#SBATCH -p lq1_cpu
#SBATCH -N 1
#SBATCH -n 40
#SBATCH -o stage43/%x_%j.log
# sbatch -J <name> -t <limit> chains.sh <list>: chains of scripts/chain.sh, 40 at a time; submit again to continue after a time limit
module load gcc/12.3.0; cd $SLURM_SUBMIT_DIR; date; hostname; bash xrun.sh $1 stage43 40; date; [ $(cut -d'|' -f1 $1 | while read n; do [ -e stage43/$n.done ] || echo x; done | wc -l) = 0 ] && touch stage43/$SLURM_JOB_NAME.all
