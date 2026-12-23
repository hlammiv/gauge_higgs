#!/usr/bin/env bash
# stage12_scan.sh <streams> <threads> <L:kappa:beta*> ... : 2O free-energy scan (docs/stage12_2O_plan.md), output stage12/
P=$1; T=$2; shift 2; mkdir -p stage12
one() { IFS=: read -r L k b <<< "$1"; o=stage12/s12_L${L}_k$k; [ -e $o.done ] && return; echo "$(date '+%F %T') run $o" >> stage12/queue.log
  sd=$(python3 -c "print(int(70000+1000*$L+10*$k))"); TI_NB=18 TI_KSW=10000 python3 scripts/ti_betac.py 2O $L $k $b 8.8 4000 $2 $sd > $o.out 2> $o.err && touch $o.done || echo "$(date '+%F %T') FAIL $o" >> stage12/queue.log; }
export -f one; printf '%s\n' "$@" | xargs -P $P -I{} bash -c "one {} $T"; echo "$(date '+%F %T') all done" >> stage12/queue.log
