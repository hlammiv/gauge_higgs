#!/usr/bin/env bash
# stage7_scan.sh <streams> <threads per stream> <L:kappa> ... : Sigma(1080) Higgs scan by free-energy matching (docs/stage7_rules.md). One output file per unit in stage7/.
P=$1; T=$2; shift 2; mkdir -p stage7
one() { L=${1%%:*}; k=${1##*:}; T=$2; case $k in 5) b=5.5;; 6) b=5.2;; 8) b=4.7;; 12) b=4.4;; *) b=4.2;; esac; [ $L = 6 ] && s=8000 || s=3000; o=stage7/s7_L${L}_k$k
  echo "$(date '+%F %T') run $o" >> stage7/queue.log; python3 scripts/ti_betac.py S1080 $L $k $b 9 $s $T $((L*100+k)) > $o.out 2> $o.err && touch $o.done || echo "$(date '+%F %T') FAIL $o" >> stage7/queue.log; }
export -f one; printf '%s\n' "$@" | xargs -P $P -I{} bash -c "one {} $T"; echo "$(date '+%F %T') all done" >> stage7/queue.log
