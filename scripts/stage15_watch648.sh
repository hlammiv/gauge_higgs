#!/usr/bin/env bash
# S648 is spread over three machines: collect results (.out only, finished ones) until all 22 are in
while :; do for s in "-p 60022 lenore_remote" "loranne"; do h=${s##* }; p=${s% *}; [ "$p" = "$s" ] && p=""
  timeout 60 rsync -a --include="S648_L*.out" --exclude="*" -e "ssh -o ConnectTimeout=15 $p" $h:higgs_matching/stage15/ stage15/in_$h/ 2>/dev/null; done
for f in $(grep -l "beta_c=" stage15/in_*/S648_L*.out 2>/dev/null); do o=stage15/$(basename $f); grep -q "beta_c=" $o 2>/dev/null || { cp $f $o; touch ${o%.out}.done; }; done
[ $(grep -l "beta_c=" stage15/S648_L[68]_k*.out | wc -l) -ge 22 ] && break; sleep 120; done
python3 scripts/global_analyze.py S648 stage15 S648 8
