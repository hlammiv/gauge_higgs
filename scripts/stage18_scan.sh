#!/usr/bin/env bash
# stage18_scan.sh <streams> <threads> <G:kappa:beta*:beta0:nb> ... : low-kappa line of S108, S216, S648 on 6^4 (free energies), output stage18/
P=$1; export T=$2; shift 2; mkdir -p stage18
one() { IFS=: read -r G k b b0 nb <<< "$1"; o=stage18/${G}_L6_b${b0}_k$k; [ -e $o.done ] && return; echo "$(date '+%F %T') run $o" >> stage18/queue_scan.log
 TI_NB=$nb TI_KSW=4000 python3 scripts/ti_betac.py $G 6 $k $b $b0 2000 $T $(python3 -c "print(int(150000+{'S108':0,'S216':10000,'S648':20000}['$G']+10*$k+$b0))") > $o.out 2> $o.err && touch $o.done || echo "FAIL $o" >> stage18/queue_scan.log; }
export -f one; printf '%s\n' "$@" | xargs -P $P -I{} bash -c 'one {}'; echo "$(date '+%F %T') all done" >> stage18/queue_scan.log
