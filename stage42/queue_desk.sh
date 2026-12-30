#!/usr/bin/env bash
# after stage 41 on the desktop: 30 more runs of each glueball point of 2T, then 2O, 2I (4 x statistics), finest first
while [ ! -e stage41/a_desk.all ]; do sleep 60; done
cat p42_g_desk.jobs p42_g2_desk.jobs > stage42/desk_all.jobs
bash xrun.sh stage42/desk_all.jobs stage42 14; touch stage42/g_desk.all
