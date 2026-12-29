#!/usr/bin/env bash
# after the Sigma(72x3) runs: (3) Sigma(36x3) action on Sigma(216x3); (2) two tunings of Sigma(36x3) on 12^4 and their checks; (1) third glueball point
while [ ! -e stage37/a_lenore.all ]; do sleep 60; done
bash xrun.sh p38_a_lenore.jobs stage38 26; touch stage38/x_S648.all
export LO_L=12 LO_TH=100 LO_MS=200 LO_DMAX=2 LO_D0=10 LO_G23=.212 LO_G33=.148 LO_CMIN=.2; M=11111000001111111111
LO_BOTH=.3 LO_X=stage36/comp_S108.txt python3 scripts/loop_opt.py S108 "$(cat stage38/startD.txt)" $M 26 24 .266 S108D > stage38/opt_S108D.log 2>&1
LO_BOTH=.1 LO_X=stage36/compC_S108.txt python3 scripts/loop_opt.py S108 "$(cat stage36/c5_S108.txt)" $M 26 24 .266 S108E > stage38/opt_S108E.log 2>&1
(python3 scripts/battery3.py stage38/opt_S108D.log D 3,7,11,15,19,23; python3 scripts/battery3.py stage38/opt_S108E.log E 3,7,11,15,19,23) > p38_b_lenore.jobs
bash xrun.sh p38_b_lenore.jobs stage38 26; touch stage38/b_lenore.all
bash xrun.sh p38_g_lenore.jobs stage38 26; touch stage38/g_lenore.all
