#!/usr/bin/env bash
# Stage 4/5 job lists (rules: docs/stage4_5_rules.md).  stage4_jobs.sh pot8 | pot12 | orbit | loops | muca
sd=7000
case $1 in
pot8|pot12) [ $1 = pot8 ] && { L=8; n="4000 20000"; } || { L=12; n="3000 10000"; sd=7100; }
  for k in 8 20 40; do case $k in 8) a=2.28;; 20) a=2.20;; 40) a=2.18;; esac; for r in 3 10 30; do for e in 0.15 0.20 0.25 0.30 0.35; do sd=$((sd+1))
    echo "s4_L${L}_k${k}_r${r}_e${e}|1|build/orbit_pot $L $((2*L)) $k $r $e $a $n $sd"; done; done; done;;
orbit) sd=7200; for k in 8 20 40; do case $k in 8) a=2.28;; 20) a=2.20;; 40) a=2.18;; esac; for r in 3 10 30; do sd=$((sd+1))
    echo "s4u_L8_k${k}_r${r}_e0.25|1|env OP_U1=1 build/orbit_pot 8 16 $k $r 0.25 $a 4000 20000 $sd"; done; done;;
loops) sd=7300; while read k bc; do for b in 1.6 1.8 2.0 2.1 2.2 2.4; do st=hot; case $b in 2.2|2.4) st=cold;; esac; for s in 1 2; do sd=$((sd+1))
    echo "s5_k${k}_b${b}_s${s}|1|build/su2_loops $k 8 $(python3 -c "print(f'{$b*$bc/2.15458:.6f}')") $st 1000 20000 $sd 5"; done; done; done <<< "8 2.2844
12 2.2359
20 2.2013
40 2.17743
80 2.16583
inf 2.15458";;
muca) sd=7400; while read k lo; do for s in 1 2 3 4 5 6; do for x in "4 100000 300000" "5 300000 1000000"; do set -- $x; sd=$((sd+1))
    echo "su2m_L$1_k${k}_s${s}|1|build/su2_muca $k $1 $2 $3 $sd $lo 0.75"; done; done; for s in 1 2; do sd=$((sd+1)); echo "su2m_L6_k${k}_s${s}|1|build/su2_muca $k 6 1000000 3000000 $sd $lo 0.75"; done
    done <<< "8 0.04
20 0.02
inf 0.0";;
esac
