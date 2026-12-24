#!/usr/bin/env bash
# stage20_scan.sh <streams> <threads> <G:kappa:beta*:nb> ... : 8^4 free-energy units close to the beta = infinity end, beta0 = 100, output stage20/
P=$1; export T=$2; shift 2; mkdir -p stage20
one() { IFS=: read -r G k b nb <<< "$1"; o=stage20/${G}_L8_b100_k$k; [ -e $o.done ] && return; echo "$(date '+%F %T') run $o" >> stage20/queue_scan.log
 TI_NB=$nb TI_KSW=1500 python3 scripts/ti_betac.py $G 8 $k $b 100 1200 $T $(python3 -c "print(int(350000+{'S108':0,'S216':10000,'S648':20000,'S1080':30000}['$G']+100*$k))") > $o.out 2> $o.err && touch $o.done || echo "FAIL $o" >> stage20/queue_scan.log; }
export -f one; printf '%s\n' "$@" | xargs -P $P -I{} bash -c 'one {}'; echo "$(date '+%F %T') all done" >> stage20/queue_scan.log
