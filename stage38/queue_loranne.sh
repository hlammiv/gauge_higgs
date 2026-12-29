#!/usr/bin/env bash
while [ ! -e stage37/a_loranne.all ]; do sleep 60; done
bash xrun.sh p38_g_loranne.jobs stage38 4; touch stage38/g_loranne.all
