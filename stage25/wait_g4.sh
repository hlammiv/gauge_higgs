# when the growth runs (heff_new) have ended: queue back to 14 cores
while [ $(ps -C heff_new -o pid= | wc -l) -gt 0 ]; do sleep 10; done
kill $(ps -eo pid=,args= | awk '$2=="bash" && $3=="scripts/polite.sh" && $4==9{print $1}'); sleep 1; (setsid nohup bash scripts/polite.sh 14 >>polite.log 2>&1 </dev/null &)
for f in stage25/g4_*.out; do echo "$f: $(grep TS $f | awk '{printf "%.2f/%.2f ",$3,$4}')"; done
