#!/usr/bin/env bash
# stage21_scan.sh <streams> <threads> <G:kappa:beta*:nb> ... : 6^4 free-energy units close to the beta = infinity end, beta0 = 100, output stage21/
P=$1; export T=$2; shift 2; mkdir -p stage21
one() { IFS=: read -r G k b nb <<< "$1"; o=stage21/${G}_L6_b100_k$k; [ -e $o.done ] && return; echo "$(date '+%F %T') run $o" >> stage21/queue_scan.log
 TI_NB=$nb TI_KSW=500 python3 scripts/ti_betac.py $G 6 $k $b 100 2500 $T $(python3 -c "print(int(450000+{'S108':0,'S216':10000,'S648':20000,'S1080':30000}['$G']+100*$k))") > $o.out 2> $o.err && touch $o.done || echo "FAIL $o" >> stage21/queue_scan.log; }
export -f one; printf '%s\n' "$@" | xargs -P $P -I{} bash -c 'one {}'; echo "$(date '+%F %T') all done" >> stage21/queue_scan.log
