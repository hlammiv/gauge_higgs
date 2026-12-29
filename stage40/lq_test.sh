#!/bin/bash
#SBATCH -A quai.lq1_cpu
#SBATCH -q test
#SBATCH -p lq1_cpu
#SBATCH -N 1
#SBATCH -n 40
#SBATCH -t 00:30:00
#SBATCH -J heff_test
#SBATCH -o stage40/test_%j.log
# check of the build on LQ: (1) same seed as the desktop, (2) 12^4 S216 against known ratios, (3) speed of the waiting glueball jobs with the node full
module load gcc/12.3.0; export OMP_NUM_THREADS=1; cd $SLURM_SUBMIT_DIR; h=build/la/heff; C=$(cat stage40/S216.txt); date; hostname
$h S216 4 $C 1 hot 200 400 7 > stage40/seed_lq.out
for r in $(seq 16); do OC_TS=500 OC_LOOPS=5 $h S216 12 $C 1 hot 400 1400 $r > stage40/cmp_$r.out & done
for r in $(seq 8); do for g in S1080 S648 2T; do eval "$(grep "^G_${g}_.*_r$r|" p38_g_lenore.jobs | cut -d'|' -f3 | sed -E 's/hot [0-9]+ [0-9]+ ([0-9]+)$/hot 20 80 \1/') > stage40/speed_${g}_$r.out" & done; done
wait; date
