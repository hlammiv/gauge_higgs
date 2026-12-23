#!/usr/bin/env bash
# stage19_scan.sh <streams> <threads> <G:kappa:beta*:beta0:nb> ... : 8^4 repeat of the stage-18 line (free energies), output stage19/
P=$1; export T=$2; shift 2; mkdir -p stage19
one() { IFS=: read -r G k b b0 nb <<< "$1"; o=stage19/${G}_L8_b${b0}_k$k; [ -e $o.done ] && return; echo "$(date '+%F %T') run $o" >> stage19/queue_scan.log
 TI_NB=$nb TI_KSW=2500 python3 scripts/ti_betac.py $G 8 $k $b $b0 1200 $T $(python3 -c "print(int(250000+{'S108':0,'S216':10000,'S648':20000}['$G']+10*$k+$b0))") > $o.out 2> $o.err && touch $o.done || echo "FAIL $o" >> stage19/queue_scan.log; }
export -f one; printf '%s\n' "$@" | xargs -P $P -I{} bash -c 'one {}'; echo "$(date '+%F %T') all done" >> stage19/queue_scan.log
