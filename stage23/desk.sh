for k in .7 1 1.5 2 2.5 2.75 3 3.25 3.5 4 5 6; do for b in 2 3 4 5 6 7 8 10 12 14 17 20 28 40; do for s in hot cold; do echo $k $b $s; done; done; done | xargs -P 13 -L1 bash -c 'o=stage23/map/m_k$0_b$1_$2.out; [ -s $o ] || HE_LOOPS=10 nice -n 19 build/heff S1080 4 $0 $1 $2 400 300 5 > $o'
touch stage23/map.done; MAX_LOAD=20 bash scripts/fill_queue.sh p23_desk.jobs stage23 14
