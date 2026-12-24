bash scripts/stage15_map.sh 24 map2.txt "8 20 80" "2.75 3 3.25 3.5 3.75 4 4.5" S648 200 200
p() { TI_NB=14 TI_KSW=1000 python3 scripts/ti_betac.py $1 6 $2 $3 $4 500 12 $((90000+$2)) > stage15/pilot_$1_k$2.out 2> stage15/pilot_$1_k$2.err; }
(p S108 8 2.9 6; p S108 20 2.7 6; p S108 80 2.6 6) & (p S216 8 3.3 6.5; p S216 20 3.0 6.5; p S216 80 2.9 6.5) & wait; touch stage15/pilot12.done
