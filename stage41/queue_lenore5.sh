#!/usr/bin/env bash
# replaces queue_lenore4.sh: first p45_lenore.jobs, then stage 41, in slots as they become free (total 26)
oth() { ps -C heff -o args= | grep -vcE "S[0-9]+ (24x8|18) 0\.7311"; }   # our programs outside the stage 41 list
cnt() { local a b; a=$(oth); sleep 4; b=$(oth); echo $((a>b?a:b)); }
export OMP_NUM_THREADS=1
while read -r l; do
  while [ $(cnt) -ge 26 ]; do sleep 30; done
  n=${l%%|*}; c=${l#*|*|}; [ -e stage41/$n.done ] || { (nice -n 19 bash -c "$c" > stage41/$n.out 2> stage41/$n.err </dev/null && touch stage41/$n.done) & sleep 2; }
done < p45_lenore.jobs
while [ $(cnt) -ge 26 ]; do sleep 30; done
bash xrun.sh p41_a_lenore.jobs stage41 1 & x=$!; sleep 5; q=$(pgrep -P $x xargs); have=1
while [ $have -lt 26 ] && kill -0 $q 2>/dev/null; do
  w=$((26-$(cnt))); while [ $have -lt $w ]; do kill -USR1 $q; have=$((have+1)); sleep 1; done; sleep 60
done
wait; touch stage41/a_lenore.all
