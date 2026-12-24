while ps -eo args | grep -qE "^[b]ash (stage23/chain.sh|scripts/fill_queue.sh p23_len)"; do sleep 15; done; MAX_LOAD=33 bash scripts/fill_queue.sh p23_lor1.jobs stage23 18
