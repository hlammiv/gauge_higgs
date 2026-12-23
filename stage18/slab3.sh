MAX_LOAD=60 bash scripts/fill_queue.sh p18_slab3.jobs stage18 24
until [ $(ls stage18/slab3_*.done | wc -l) -ge 18 ]; do sleep 5; done
touch stage18/slab3.finished
