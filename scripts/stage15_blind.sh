#!/usr/bin/env bash
# stage15_blind.sh <G> <beta0> <name> "<remark>": write and commit the blind value of a group from the fixed-rule analysis
G=$1; a=$(python3 scripts/global_analyze.py $G stage15 $G $2); [ $(echo "$a" | grep -c "RESULT BY THE RULE") = 1 ] || { echo "no result"; exit 1; }; [ -e docs/stage15_blind_$G.md ] && { echo exists; exit 1; }
if echo "$a" | grep -q "needs gap\|phase jump"; then echo "$a" | grep "needs gap\|phase jump"; [ "$4" = "" ] && exit 1; fi
v=$(echo "$a" | grep RULE | sed -E 's/.*quartic ([0-9.]+) \+- ([0-9.]+) .*/\1 +- \2/')
{ echo "# Stage 15 BLIND result: $3, kappa -> infinity ($(date '+%F %H:%M')). Committed BEFORE any pure run of this group"; echo "**beta_c(kappa -> infinity) = $v** (rules: stage15_rules.md). $4"; echo '```'; echo "$a"; echo '```'; } > docs/stage15_blind_$G.md
git add docs/stage15_blind_$G.md scripts/stage15_blind.sh; git add -f stage15/${G}_L*.out; git commit -qm "Blind $3 prediction: beta_c = $v, before any pure run

Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_012QDTChqTKtpv2Hr4n8Nh2X"; git log --oneline | head -1
