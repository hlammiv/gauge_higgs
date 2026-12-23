#!/usr/bin/env bash
# start_stage9.sh <jobs> <cap> <max load>
mkdir -p stage9; MAX_LOAD=$3 setsid nohup bash scripts/fill_queue.sh $1 stage9 $2 > /dev/null 2>&1 < /dev/null & q=$!
setsid nohup bash scripts/guard.sh $2 $q > stage9/guard.log 2>&1 < /dev/null & echo "queue $q guard $!"
