while ps -eo args | grep -q "^[b]ash scripts/fill_queue.sh p23_len.jobs"; do sleep 15; done; MAX_LOAD=33 bash scripts/fill_queue.sh p23_len2.jobs stage23 18
