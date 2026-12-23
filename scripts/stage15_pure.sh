#!/usr/bin/env bash
# stage15_pure.sh <G> <beta*> <beta0>: pure group, 6^4 (20000 sweeps) and 8^4 (10000), after the blind commit
export OMP_NUM_THREADS=1; git ls-files --error-unmatch docs/stage15_blind_$1.md >/dev/null || exit 1
python3 scripts/ti_pure.py $1 6 $2 $3 20000 7 601 > stage15/pure_$1_L6.out 2>&1 & python3 scripts/ti_pure.py $1 8 $2 $3 10000 7 801 > stage15/pure_$1_L8.out 2>&1; wait; tail -qn1 stage15/pure_$1_L*.out
