until [ $(cut -d'|' -f1 p25_rf_desk.jobs p25_rf_len.jobs | sed 's#.*#stage25/gs/&.done#' | xargs ls 2>/dev/null | wc -l) -ge 95 ]; do sleep 60; bash stage25/sync.sh 2>/dev/null
 timeout 60 rsync -a --exclude=queue.log --exclude='*.txt' -e "ssh -p 60022 -o ConnectTimeout=15" lenore_remote:higgs_matching/stage24/ stage24/ 2>/dev/null; done
for g in 2T 2O 2I S108 S216 S648 S1080; do python3 scripts/heff_ground.py ana $g | grep -v " r="; done | cut -c1-200
