#!/usr/bin/env bash
# stage10_scan.sh <streams> <threads> <L:kappa:beta*> ... : 2T free-energy scan (docs/stage10_rules.md), output stage10/
P=$1; T=$2; shift 2; mkdir -p stage10
one() { IFS=: read -r L k b <<< "$1"; o=stage10/s10_L${L}_k$k; [ -e $o.done ] && return; echo "$(date '+%F %T') run $o" >> stage10/queue.log
  sd=$(python3 -c "print(int(60000+1000*$L+10*$k))"); TI_NB=18 TI_KSW=10000 python3 scripts/ti_betac.py 2T $L $k $b 6 4000 $2 $sd > $o.out 2> $o.err && touch $o.done || echo "$(date '+%F %T') FAIL $o" >> stage10/queue.log; }
export -f one; printf '%s\n' "$@" | xargs -P $P -I{} bash -c "one {} $T"; echo "$(date '+%F %T') all done" >> stage10/queue.log
