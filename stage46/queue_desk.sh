#!/usr/bin/env bash
# 12-30: low-kappa lines, scaling-onset loops and potential check go before the 2T glueball runs that have not started. xargs 1739855 (stage42/desk_all.jobs) is stopped and resumed afterwards; its 14 running chains go on.
while [ "$(ls stage42/G_2T_18_1.24_r1[1-9].done stage42/G_2T_18_1.24_r2[0-4].done 2>/dev/null | wc -l)" -lt 8 ]; do sleep 60; done
bash xrun.sh p53_desk.jobs stage46 14; touch stage46/p50_desk.all stage46/p51_desk.all
kill -CONT 1739855
