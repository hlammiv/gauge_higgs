# xrun.sh <jobs> <outdir> <parallel>: short jobs name|1|command without start delay
export OMP_NUM_THREADS=1; mkdir -p $2; O=$2 nice -n 19 xargs -a $1 -P $3 -d '\n' -I{} bash -c 'IFS="|" read -r n t c <<< "$0"; [ -e $O/$n.done ] || { bash -c "$c" > $O/$n.out 2>$O/$n.err && touch $O/$n.done; }' {}
