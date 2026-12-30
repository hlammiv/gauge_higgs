#!/usr/bin/env bash
# replaces queue_loranne.sh: start with the 2 free cores, 4 when stage 37 has ended
bash xrun.sh p38_g_loranne.jobs stage38 2 & x=$!; sleep 5; q=$(pgrep -P $x xargs)
while [ ! -e stage37/a_loranne.all ]; do sleep 60; done
kill -USR1 $q; sleep 1; kill -USR1 $q; wait $x; touch stage38/g_loranne.all
