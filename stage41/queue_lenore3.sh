#!/usr/bin/env bash
# replaces queue_lenore2.sh: first the 6 extra T = 6 runs of Sigma(72x3), then stage 41, both in slots as stage 37 frees them (total 26)
c1() { ps -C heff -o args= | grep -cE "S216 ([0-9x]* 2.6418|18x6 0.7311)"; }
cnt() { local a b; a=$(c1); sleep 4; b=$(c1); echo $((a>b?a:b)); }   # larger of two samples: a run being replaced is not a free slot
export OMP_NUM_THREADS=1
while read -r l; do
  while [ $(cnt) -ge 26 ]; do sleep 30; done
  n=${l%%|*}; c=${l#*|*|}; [ -e stage41/$n.done ] || { (nice -n 19 bash -c "$c" > stage41/$n.out 2> stage41/$n.err </dev/null && touch stage41/$n.done) & sleep 2; }
done < p43_lenore.jobs
while [ $(cnt) -ge 26 ]; do sleep 30; done
bash xrun.sh p41_a_lenore.jobs stage41 1 & x=$!; sleep 5; q=$(pgrep -P $x xargs); have=1
while [ $have -lt 26 ] && kill -0 $q 2>/dev/null; do
  w=$((26-$(cnt))); while [ $have -lt $w ]; do kill -USR1 $q; have=$((have+1)); sleep 1; done; sleep 60
done
wait; touch stage41/a_lenore.all
