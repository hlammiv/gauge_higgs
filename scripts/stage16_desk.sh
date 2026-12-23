#!/usr/bin/env bash
# rest of the 2O campaign on the desktop (docs/stage12_2O_plan.md items 5): beta = infinity end, low-kappa line, loops below the line. stage16_desk.sh <threads>
T=$1; mkdir -p stage16; export OMP_NUM_THREADS=1
one() { IFS='|' read -r n t c <<< "$1"; [ -e stage16/$n.done ] && return; nice -n 19 bash -c "$c" > stage16/$n.out 2> stage16/$n.err && touch stage16/$n.done || echo "$(date '+%F %T') FAIL $n" >> stage16/queue.log; }; export -f one
par() { xargs -P $T -d '\n' -I{} bash -c 'one "$1"' _ {}; echo "$(date '+%F %T') part done" >> stage16/queue.log; }
sd=97000
for L in 6 8 12; do for k in 0.505 0.510 0.515 0.520 0.525 0.530 0.535 0.540 0.545; do for s in hot cold slab; do sd=$((sd+1)); echo "spin_L${L}_k${k}_$s|1|GRP=2O build/orbit_spin_g $L $k $s $([ $s = slab ] && echo 100 || echo 1000) 6000 $sd"; done; done; done | par
for L in 6 8; do for x in 1.25:6.9 1.5:5.8 2:4.85 2.5:4.22 3:3.95 4:3.64 5:3.54 6:3.46; do k=${x%:*}; o=stage16/s12_L${L}_k$k; [ -e $o.done ] && continue
  TI_NB=18 TI_KSW=10000 python3 scripts/ti_betac.py 2O $L $k ${x#*:} 8.8 4000 $T $(python3 -c "print(int(78000+1000*$L+10*$k))") > $o.out 2> $o.err && touch $o.done; done; done; echo "$(date '+%F %T') line done" >> stage16/queue.log
for s in 1 2; do for x in 3:3.9 4:3.6 6:3.45 8:3.376 12:3.3056 20:3.2552 40:3.2198 80:3.2027 inf:3.1862; do for f in .95 .98 .995; do sd=$((sd+1)); b=$(python3 -c "print(f'{$f*${x#*:}:.4f}')"); echo "s9_2O_k${x%:*}_b${b}_s$s|1|GRP=2O build/su2_loops_g ${x%:*} 12 $b hot 500 4000 $sd 5"; done; done; done | par
touch stage16/desk.done
