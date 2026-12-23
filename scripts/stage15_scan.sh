#!/usr/bin/env bash
# stage15_scan.sh <threads> <G:L:kappa:beta*:beta0:sweeps:ksweeps> ... : free-energy scan of the other SU(3) groups (docs/stage15_rules.md), locked Higgs model only; output stage15/
T=$1; shift; mkdir -p stage15
for x in "$@"; do IFS=: read -r G L k b b0 n nk <<< "$x"; o=stage15/${G}_L${L}_k$k; [ -e $o.done ] && continue; echo "$(date '+%F %T') run $o" >> stage15/queue_$G.log
  sd=$(python3 -c "print({'S108':100000,'S216':110000,'S180':130000,'S504':140000,'S648':120000}['$G']+1000*$L+$k)"); TI_NB=18 TI_KSW=$nk python3 scripts/ti_betac.py $G $L $k $b $b0 $n $T $sd > $o.out 2> $o.err && touch $o.done || echo "$(date '+%F %T') FAIL $o" >> stage15/queue_$G.log; done
echo "$(date '+%F %T') all done: $G" >> stage15/queue_$G.log
