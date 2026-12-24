until [ $(cut -d'|' -f1 p25_gs_desk.jobs p25_gs_len.jobs | sed 's#.*#stage25/gs/&.done#' | xargs ls 2>/dev/null | wc -l) -ge 216 ]; do sleep 60; bash stage25/sync.sh 2>/dev/null; done
for g in 2T 2O 2I S108 S216 S648 S1080; do python3 scripts/heff_ground.py ana $g; done
