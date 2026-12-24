for L in 6 8; do o=stage16/s12_L${L}_k2; TI_NB=18 TI_KSW=10000 python3 scripts/ti_betac.py 2O $L 2 4.75 8.8 4000 7 $((79000+L)) > $o.out 2> $o.err && touch $o.done; done; touch stage16/k2.done
