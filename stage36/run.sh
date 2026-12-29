#!/usr/bin/env bash
# waits for the glueball jobs of this machine, then: known ordered states and new ones from cooling, Sigma(36x3) action on Sigma(72x3), tuning of both groups towards b = 6 (one after the other, 14 replicas)
while [ ! -e stage35/a_desk.all ]; do sleep 30; done
bash stage25/xrun.sh p36_a_desk.jobs stage36 14
M=11111100001111111111
for g in S216 S108; do
  python3 scripts/comp_build.py $g .1 .5 > stage36/comp_$g.log 2>&1
  D0=15; [ $g = S108 ] && D0=8
  X=""; [ -s stage36/comp_$g.txt ] && X="LO_X=stage36/comp_$g.txt"
  env LO_BOTH=.5 LO_D0=$D0 LO_DMAX=3 LO_G23=.215 LO_CMIN=.22 $X python3 scripts/loop_opt.py $g "$(cat stage36/start_$g.txt)" $M 14 30 .27 ${g}A > stage36/opt_${g}A.log 2>&1
  touch stage36/opt_${g}A.done
done
touch stage36/run.all
