#!/usr/bin/env bash
# after.sh <previous jobs file> <previous outdir> <jobs> <outdir> <cap>: wait until every job of the previous list has been STARTED, then fill_queue.
n=$(grep -c . $1); until [ "$(grep -c ' run ' $2/queue.log 2>/dev/null)" -ge $n ]; do sleep 20; done; sleep 15; exec scripts/fill_queue.sh $3 $4 $5
