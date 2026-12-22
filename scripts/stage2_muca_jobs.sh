#!/usr/bin/env bash
# Second beta_c locator: 36 one-thread jobs. arg: loranne | lenore
sd=700
for L in 6 8; do for r in 1 2; do for q in 2 3 4; do for k in 3 5 8; do sd=$((sd+1))
  [ $L = 6 ] && n="400000 800000" || n="300000 600000"
  h=lenore; [ $L = 6 ] && [ $r = 1 ] && [ $k != 8 ] && h=loranne       # 6 jobs
  [ $L = 6 ] && [ $r = 1 ] && [ $k = 8 ] && [ $q != 2 ] && h=loranne    # +2
  [ $h = $1 ] && echo "mu_L${L}_q${q}_k${k}_r${r}|1|build/u1_muca $q $L $k $n $sd"
done; done; done; done; true
