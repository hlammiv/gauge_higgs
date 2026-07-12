#!/usr/bin/env bash
# Phase-1 grid, LOW-kappa band only (k<=6). The expensive high-k tail (8,10,12,16) is OFFLOADED to the
# local desktop (scripts/su2_bt_phase1_grid_local.sh), so lenore must NOT redo it -> frees lenore sooner.
# Skip-guard preserves every already-finished point; only unfinished/killed-partial points are (re)run.
set -u; cd "$(dirname "$0")/.."
FC="0.1287,0.1548,0.1835,0.2399,0.0056,0.1745,0.1130"
D=su2_bt_B/phase1_grid; mkdir -p "$D"
NMEAS=2500; MAXJOBS=14
ntherm_of(){ local k=$1; awk -v k="$k" 'BEGIN{ if(k+0<=3) print 400; else if(k+0<=6) print 700; else print 1000 }'; }
run(){ local k=$1 b=$2 st=$3 sd=$4; local nt=$(ntherm_of "$k")
  local ce=""; [ "$st" = cold ] && ce="GH_COLD=1"
  env GH_FROZEN=1 GH_GUPD=4,1,2 GH_PROGRESS=1 $ce GH_DUMP_LLINK="$D/ser_k${k}_b${b}_${st}.dat" OMP_NUM_THREADS=2 nice -n 5 \
    build/gh_string 6 6 "$b" "$k" 0.113 "$FC" "$nt" "$NMEAS" 20 0.5 "$sd" > "$D/g_k${k}_b${b}_${st}.out" 2>&1; }
sd=20000
for k in 0 1 2 3 3.5 4 5 6; do             # k>=8 intentionally DROPPED -> local owns the high-k tail
  for b in 0.4 0.6 0.8 1.0 1.2 1.4 1.6 1.8 2.0 2.2 2.4 2.6 2.8; do
    for st in cold hot; do
      sd=$((sd+1))                          # keep seed alignment stable across restart
      f="$D/g_k${k}_b${b}_${st}.out"
      grep -q "chi_plaq =" "$f" 2>/dev/null && continue   # already finished -> preserve, don't redo
      run "$k" "$b" "$st" "$sd" &
      while [ "$(jobs -rp|wc -l)" -ge "$MAXJOBS" ]; do wait -n; done
    done
  done
done
wait; echo "# DONE phase1_grid (low-k k<=6; k>=8 offloaded to local) $(date)"
