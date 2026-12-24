export OMP_NUM_THREADS=1
for j in "1 4.1 1" "1 4.2 2" "1.5 4.8 3" "1.5 4.9 4" "1.5 5 5" "0.8 3.95 6"; do echo $j; done | xargs -P 6 -L1 bash -c 'n=stage25/an4_$2; HE_SAVE=$n.cfg HE_TS=1000 nice -n19 stdbuf -oL build/heff S1080 4 $0 $1 stage25/c4_k1.5a_b7.cfg 0 12000 5$2 > $n.out; HE_STRUCT=1 HE_SAVE=${n}_c.cfg HE_TS=250 nice -n19 build/heff S1080 4 1.5 8 $n.cfg 0 1500 5 > ${n}_c.out'
