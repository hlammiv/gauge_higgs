#!/usr/bin/env bash
# after the Sigma(72x3) runs of stage 37: T_c and tension with the 4-term action
while [ ! -e stage37/a_lenore.all ]; do sleep 60; done
bash xrun.sh p41_a_lenore.jobs stage41 26; touch stage41/a_lenore.all
