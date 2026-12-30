#!/usr/bin/env bash
# after stage 41 on the desktop: 30 more runs of each 2T glueball point (4 x statistics), finest first
while [ ! -e stage41/a_desk.all ]; do sleep 60; done
bash xrun.sh p42_g_desk.jobs stage42 10; touch stage42/g_desk.all
