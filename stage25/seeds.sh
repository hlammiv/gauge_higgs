# several independent growths of the crystal on 4^4 at kappa 1.5, then cooled
export OMP_NUM_THREADS=1; echo 11 12 13 14 15 16 | tr ' ' '\n' | xargs -P 3 -I{} bash -c 'n=stage25/sd_{}; HE_SAVE=$n.cfg HE_TS=1000 nice -n19 build/heff_new S1080 4 1.5 6.75 hot 0 14000 {} > $n.out; HE_STRUCT=1 HE_SAVE=${n}_c.cfg HE_TS=500 nice -n19 build/heff_new S1080 4 1.5 9 $n.cfg 0 1500 5 > ${n}_c.out'
