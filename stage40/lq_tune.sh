#!/bin/bash
#SBATCH -A quai.lq1_cpu
#SBATCH -q opp
#SBATCH -p lq1_cpu
#SBATCH -N 1
#SBATCH -n 40
#SBATCH -t 08:00:00
#SBATCH -o stage40/%x_%j.log
# sbatch -J tuneD tune.sh D: tuning of Sigma(36x3) on 12^4 (settings of stage38/queue_lenore.sh, 40 replicas instead of 26), then its checks on the same node
module load gcc/12.3.0; cd $SLURM_SUBMIT_DIR; date; hostname; T=$1; M=11111000001111111111; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=4
export LO_L=12 LO_TH=100 LO_MS=200 LO_DMAX=2 LO_D0=10 LO_G23=.212 LO_G33=.148 LO_CMIN=.2
if [ $T = D ]; then export LO_BOTH=.3 LO_X=stage36/comp_S108.txt; S=stage38/startD.txt; else export LO_BOTH=.1 LO_X=stage36/compC_S108.txt; S=stage36/c5_S108.txt; fi
venv/bin/python scripts/loop_opt.py S108 "$(cat $S)" $M 40 24 .266 S108$T > stage38/opt_S108$T.log 2>&1; date
venv/bin/python scripts/battery3.py stage38/opt_S108$T.log $T 3,7,11,15,19,23 > p38_b$T.jobs; bash xrun.sh p38_b$T.jobs stage38 40; date
