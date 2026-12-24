until [ $(ls stage25/half/hp8*.done 2>/dev/null | wc -l) -ge 11 ]; do sleep 20; done
for f in $(ls -v stage25/half/hp8*.out); do echo "$f: $(grep TS $f | awk '{printf "%.2f/%.2f ",$3,$4}')"; done
