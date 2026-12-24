# wedge.sh <jobfile> <parallel>: after our other queues here have finished; short jobs without the 5 s start delay
while ps -eo args | grep -qE "^bash (scripts/fill_queue.sh p23|stage23/chain)"; do sleep 10; done
mkdir -p stage23/wedge; export OMP_NUM_THREADS=1
cut -d'|' -f1,3 $1 | tr '|' ' ' | xargs -P $2 -L1 bash -c 'o=stage23/wedge/$0; [ -e $o.done ] || { nice -n 19 "$@" > $o.out && touch $o.done; }'
touch stage23/wedge_$(basename $1 .jobs).finished
