until [ $(ls stage25/an4_?_c.cfg 2>/dev/null | wc -l) -ge 6 ] && [ $(grep -l "ms/sweep" stage25/hf8*.out 2>/dev/null | wc -l) -ge 9 ]; do sleep 15; done
timeout 60 rsync -a -e "ssh -p 60022 -o ConnectTimeout=15" lenore_remote:higgs_matching/stage25/ stage25/
for f in stage25/hf8*.out stage25/an4*.out; do echo "$f: $(grep TS $f | awk '{printf "%.2f/%.2f ",$3,$4}')"; done; grep TRACES stage25/an4*_c.out | cut -c1-140
for f in stage25/cr_*.out; do echo "$f $(grep TS $f | tail -1)"; done
