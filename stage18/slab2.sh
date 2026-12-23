MAX_LOAD=60 bash scripts/fill_queue.sh p18_slab2.jobs stage18 24
until [ $(ls stage18/slab_*.done | wc -l) -ge $(cat p18_slab.jobs p18_slab2.jobs | wc -l) ]; do sleep 5; done
touch stage18/slab2.finished
