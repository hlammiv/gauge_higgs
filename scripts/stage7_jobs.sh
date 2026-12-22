#!/usr/bin/env bash
# stage7_jobs.sh map: coarse Sigma(1080) map, locked (6,0) Higgs. name|threads|command. No pure-group jobs here (blind rule).
[ "$1" = map ] || { echo "usage: $0 map" >&2; exit 1; }
s=9700; for LT in "6 12 3000 10000" "4 8 4000 12000"; do set -- $LT; for k in 3 5 8 12 20 40 80; do for e in 0.10 0.20 0.30 0.40 0.50 0.60; do s=$((s+1))
  echo "s7m_L$1_k${k}_e$e|1|build/orbit_mixed_su3 S1080 $1 $2 $k $e 4 $3 $4 $s"; done; done; done
