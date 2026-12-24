while :; do rsync -a --exclude="*.log" -e "ssh -p 60022" lenore_remote:higgs_matching/stage20n/ stage20n/
 d=$(cut -d'|' -f1 p20_nodes_desk.jobs | while read j; do [ -e stage20n/$j.done ] || echo $j; done | wc -l)
 r=$(timeout 40 ssh -o ConnectTimeout=15 -p 60022 lenore_remote 'cd higgs_matching; echo $(cat stage20/S*.out | grep -c "beta_c=") $(ls stage20n/*.done | wc -l) $(ls stage20r/*.done | wc -l)'); set -- $r
 [ "$d" = 0 ] && [ "${1:-0}" -ge 10 ] && [ "${2:-0}" -ge 107 ] && [ "${3:-0}" -ge 176 ] && break; sleep 120
done
for x in stage20 stage20n stage20r; do rsync -a --exclude='*.log' -e "ssh -p 60022" lenore_remote:higgs_matching/$x/ $x/; done; rsync -a --exclude='*.log' loranne:higgs_matching/su3curve/ su3curve/; echo all synced; date
