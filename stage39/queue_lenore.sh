#!/usr/bin/env bash
# after the stage 38 queue: reduced actions (4, 6, 10 terms) for Sigma(72x3)
while [ ! -e stage38/g_lenore.all ]; do sleep 60; done
bash xrun.sh p39_a_lenore.jobs stage39 26; touch stage39/a_lenore.all
