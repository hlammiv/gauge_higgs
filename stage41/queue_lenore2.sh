#!/usr/bin/env bash
# replaces queue_lenore.sh: start stage 41 now with the free slots, take over the slots of stage 37 as its runs end (total 26)
s37() { ps -C heff -o args= | grep -c "S216 [0-9x]* 2.6418"; }
bash xrun.sh p41_a_lenore.jobs stage41 3 & x=$!; sleep 5; q=$(pgrep -P $x xargs); have=3
while [ $have -lt 26 ] && kill -0 $q 2>/dev/null; do
  sleep 60; if [ -e stage37/a_lenore.all ]; then w=26; else w=$((26-$(s37))); fi
  while [ $have -lt $w ]; do kill -USR1 $q; have=$((have+1)); sleep 1; done
done
wait $x; touch stage41/a_lenore.all
