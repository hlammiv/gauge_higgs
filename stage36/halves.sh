C=2.6418,-3.2643,0.4326,1.2210,0.5758,0.2886,0.0000,0.0000,0.0000,0.0000,0.6894,-0.6047,-0.2013,0.2696,-0.4646,0.6546,-1.3930,0.0813,-0.0951,0.9043
( LA_X=1 OC_SAVE=stage36/ho.cfg nice -n 19 build/la/heff S216 8 $C 1.25 stage29/EM_S216_QX_b36_L4_s6.h.cfg 0 1500 1 >/dev/null & OC_SAVE=stage36/hu.cfg nice -n 19 build/la/heff S216 8 $C 1.16 hot 400 200 1 > /dev/null & OC_SAVE=stage36/ho2.cfg nice -n 19 build/la/heff S216 8 $C 1.25 stage29/EM_S216_QX_b36_L4_s6.h.cfg 0 1500 2 >/dev/null & wait )
python3 scripts/half.py stage36/ho.cfg stage36/hu.cfg stage36/hh1.cfg; python3 scripts/half.py stage36/ho2.cfg stage36/hu.cfg stage36/hh2.cfg
for s in 1 1.08 1.12 1.16 1.2 1.25; do for r in 1 2 3; do k=$((r%2+1)); echo "HH_${s}_r$r|1|OC_TS=300 build/la/heff S216 8 $C $s stage36/hh$k.cfg 0 3600 $r"; done; done > p36_d_lenore.jobs
bash xrun.sh p36_d_lenore.jobs stage36 18; touch stage36/d_lenore.all
