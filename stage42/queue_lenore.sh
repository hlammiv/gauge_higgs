#!/usr/bin/env bash
# after stage 41: Sigma(72x3) at T = 8, larger strengths
while [ ! -e stage41/a_lenore.all ]; do sleep 60; done
bash xrun.sh p42_a_lenore.jobs stage42 26; touch stage42/a_lenore.all
