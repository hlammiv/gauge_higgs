#!/usr/bin/env bash
# Sigma(1080) line at kappa = 2-4.5 by free energies (docs/stage13_rules.md). Entries L:kappa:beta*:beta0:nodes
mkdir -p stage13; [ -e stage13/lock ] && exit 1; touch stage13/lock
one() { IFS=: read -r L k b b0 nb <<< "$1"; o=stage13/s13_L${L}_k$k; echo "$(date '+%F %T') run $o" >> stage13/queue.log
  TI_NB=$nb TI_KSW=4000 python3 scripts/ti_betac.py S1080 $L $k $b $b0 1500 $2 $(python3 -c "print(int(80000+1000*$L+10*$k))") > $o.out 2> $o.err && touch $o.done || echo "$(date '+%F %T') FAIL $o" >> stage13/queue.log; }
for u in 6:4.5:6.3:9:18 6:4:7.1:9:18 6:3.5:8.3:9:20 6:3:10.5:22:24 6:2.5:15:22:32 6:2:35:60:48; do one $u 18; done
for u in 8:4.5:6.3:9:18 8:4:7.1:9:18 8:3:10.5:22:24; do t=$((30-$(ps -o pid= -C orbit_pot6 | wc -l))); one $u $t; done
echo "$(date '+%F %T') all done" >> stage13/queue.log
