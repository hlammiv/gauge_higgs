#!/usr/bin/env bash
# starts the lines of p52_lenore.jobs one by one, each as soon as fewer than 26 of our heff runs exist (running or paused)
export OMP_NUM_THREADS=1; O=stage41
while IFS="|" read -r n t c <&3; do
  while [ "$(pgrep -u $USER -x heff | wc -l)" -ge 26 ]; do sleep 60; done
  [ -e $O/$n.done ] || (nice -n 19 bash -c "$c" > $O/$n.out 2>$O/$n.err && touch $O/$n.done) & sleep 30
done 3< p52_lenore.jobs
wait; touch stage41/p52.all
