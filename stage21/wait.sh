while :; do rsync -a --exclude="*.log" -e "ssh -p 60022" lenore_remote:higgs_matching/stage20n/ stage20n/; rsync -a --exclude="*.log" -e "ssh -p 60022" lenore_remote:higgs_matching/stage21/ stage21/
 [ $(ls stage21/S*.done 2>/dev/null | wc -l) -ge 10 ] && [ $(ls stage20n/*_L6_*.done | wc -l) -ge 144 ] && break; sleep 90; done; python3 -c pass; LL=6 python3 scripts/stage20_analyze.py
