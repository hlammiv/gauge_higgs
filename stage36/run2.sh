#!/usr/bin/env bash
# Sigma(36x3), second tuning: rectangle off (reflection positive by construction), starts after the checks of Sigma(72x3)
while [ ! -e stage36/b_desk.all ]; do sleep 20; done
C=$(python3 -c "c=open('stage36/start_S108.txt').read().strip().split(','); c[5]='0'; print(','.join(c))")
LO_BOTH=.5 LO_D0=8 LO_DMAX=3 LO_G23=.215 LO_CMIN=.22 LO_X=stage36/comp_S108.txt python3 scripts/loop_opt.py S108 "$C" 11111000001111111111 14 36 .27 S108B > stage36/opt_S108B.log 2>&1
touch stage36/run2.all
