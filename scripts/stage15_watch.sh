#!/usr/bin/env bash
# stage15_watch.sh <G>: returns when all 11 8^4 units (lenore) and 11 6^4 units (either machine) of group G are done; fresh connection every 2 minutes
G=$1; while :; do timeout 40 rsync -a -e "ssh -o ConnectTimeout=15 -p 60022" "lenore_remote:higgs_matching/stage15/${G}_L*" stage15/ 2>/dev/null
[ $(grep -l "beta_c=" stage15/${G}_L8_k*.out 2>/dev/null | wc -l) -ge 11 ] && [ $(grep -l "beta_c=" stage15/${G}_L6_k*.out 2>/dev/null | wc -l) -ge 11 ] && break; sleep 120; done
cat stage15/${G}_L*.err; python3 scripts/global_analyze.py $G stage15 $G $2
