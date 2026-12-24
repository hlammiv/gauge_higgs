export OMP_NUM_THREADS=1; A=stage25/c4_k1.5a_b7.cfg
for j in "1.5 5.0" "1.5 5.2" "1.5 5.4" "1.5 5.6" "1.5 5.8" "1 4.6" "1 4.9" "2 5.9" "2 6.2"; do echo $j; done | xargs -P 6 -L1 bash -c 'HE_TS=100 nice -n19 stdbuf -oL build/heff S1080 8 $0 $1 half:'$A':hot 0 1500 9 > stage25/hf8_k$0_b$1.out'
