#!/usr/bin/env bash
# stage7b_scan.sh <streams> <threads> <L:kappa:beta*> ... : second Sigma(1080) scan (docs/stage7_rules.md), output stage7b/
P=$1; T=$2; shift 2; mkdir -p stage7b
one() { IFS=: read -r L k b <<< "$1"; [ $L = 6 ] && s=3000 ks=8000 || s=2000 ks=20000; o=stage7b/s7b_L${L}_k$k; echo "$(date '+%F %T') run $o" >> stage7b/queue.log
  TI_NB=18 TI_KSW=$ks python3 scripts/ti_betac.py S1080 $L $k $b 9 $s $2 $((50000+L*1000+k)) > $o.out 2> $o.err && touch $o.done || echo "$(date '+%F %T') FAIL $o" >> stage7b/queue.log; }
export -f one; printf '%s\n' "$@" | xargs -P $P -I{} bash -c "one {} $T"; echo "$(date '+%F %T') all done" >> stage7b/queue.log
