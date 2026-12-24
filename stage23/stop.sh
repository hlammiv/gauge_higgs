for p in $(ps -u $USER -o pid=,args= | grep -E "bash (scripts/fill_queue.sh p23|stage23/desk.sh)" | grep -v grep | awk '{print $1}'); do kill $p; done; sleep 1
for p in $(ps -u $USER -o pid= -C heff); do [ "$(cat /proc/$p/comm 2>/dev/null)" = heff ] && kill -CONT $p && kill $p; done; sleep 1; ps -u $USER -o comm= | grep -c '^heff'
