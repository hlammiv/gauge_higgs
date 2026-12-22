#!/usr/bin/env bash
# Single-instance, load- and memory-gated job queue.   campaign_queue.sh <jobs.txt> <outdir>
# jobs.txt lines:  name|threads|command      (stdout -> outdir/name.out; finished jobs leave name.done and are skipped)
# Caps (env): MAX_THREADS=16 (sum over our jobs)  MAX_LOAD=26  MIN_FREE_GB=20  MEM_MB=1000 (hard, per job)  POLL=20
set -u
JOBS=$1; OUT=$2; mkdir -p "$OUT"
MAX_THREADS=${MAX_THREADS:-16}; MAX_LOAD=${MAX_LOAD:-26}; MIN_FREE_GB=${MIN_FREE_GB:-20}; MEM_MB=${MEM_MB:-1000}; POLL=${POLL:-20}
exec 9>"${TMPDIR:-/tmp}/higgs_campaign_queue.$(id -u).lock"; flock -n 9 || { echo "another campaign queue is running"; exit 1; }
export XDG_RUNTIME_DIR=${XDG_RUNTIME_DIR:-/run/user/$(id -u)}
if systemd-run --user --scope -q -p MemoryMax=50M true 2>/dev/null; then CAP=scope; else CAP=ulimit; fi
log(){ echo "$(date '+%F %T') $*" | tee -a "$OUT/queue.log"; }
declare -A TH; used=0
reap(){ for p in "${!TH[@]}"; do kill -0 "$p" 2>/dev/null || { wait "$p"; used=$((used-TH[$p])); unset "TH[$p]"; }; done; }
room(){ local l f; l=$(cut -d' ' -f1 /proc/loadavg); f=$(awk '/MemAvailable/{print int($2/1048576)}' /proc/meminfo)
  (( used + $1 <= MAX_THREADS )) && (( f >= MIN_FREE_GB )) && awk -v l="$l" -v t="$1" -v m="$MAX_LOAD" 'BEGIN{exit !(l+t<=m)}'; }
run(){ local n=$1 t=$2 c=$3 rc; export OMP_NUM_THREADS=$t
  if [ $CAP = scope ]; then systemd-run --user --scope -q -p MemoryMax=${MEM_MB}M -p MemorySwapMax=0 nice -n ${NICE:-10} bash -c "$c"
  else ( ulimit -v $((MEM_MB*1024)); exec nice -n ${NICE:-10} bash -c "$c" ); fi >"$OUT/$n.out" 2>"$OUT/$n.err" 9>&-; rc=$?
  if [ $rc = 0 ]; then touch "$OUT/$n.done"; else echo "$(date '+%F %T') FAIL $n rc=$rc" >>"$OUT/queue.log"; fi; }
log "start cap=$CAP threads<=$MAX_THREADS load<=$MAX_LOAD free>=${MIN_FREE_GB}G mem/job=${MEM_MB}M"
while IFS='|' read -r n t c <&3; do
  [[ -z $n || $n == \#* || -e $OUT/$n.done ]] && continue
  if (( t > MAX_THREADS )); then log "SKIP $n needs $t threads"; continue; fi
  reap; until room "$t"; do sleep "$POLL"; reap; done
  [[ -e $OUT/$n.done ]] && { log "skip $n (marked done while waiting)"; continue; }
  run "$n" "$t" "$c" & TH[$!]=$t; used=$((used+t)); log "run $n ($t thr, $used in use)"; sleep "${STAGGER:-2}"
done 3<"$JOBS"
wait; log "all done"
