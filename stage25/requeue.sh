# requeue.sh <running list> <new list> <outdir> <cap> <maxload>: stop the main loop of the queue on <running list> (its running jobs go on), start one on the jobs of <new list> that were never started
m=$(ps -eo pid=,ppid=,args= | awk -v j=$1 '$3=="bash" && $4=="scripts/fill_queue.sh" && $5==j{a[$1]=$2} END{for(p in a) if(!(a[p] in a)) print p}'); echo "main loop: $m"; [ $(echo $m | wc -w) = 1 ] || { echo "not exactly one"; exit 1; }
kill $m; sleep 1; awk '$3=="run"{print $4}' $3/queue.log > $3/started.txt; awk -F'|' 'NR==FNR{s[$1]=1;next} !($1 in s)' $3/started.txt $2 > $2.rest; echo "left: $(wc -l < $2.rest), started: $(wc -l < $3/started.txt)"
(MAX_LOAD=$5 setsid nohup bash scripts/fill_queue.sh $2.rest $3 $4 >/dev/null 2>&1 </dev/null &)
