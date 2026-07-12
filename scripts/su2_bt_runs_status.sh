#!/usr/bin/env bash
# Collect in-progress run status from lenore: per-proc elapsed+args, and any '# PROGRESS' lines from .out.
set -u; cd "$(dirname "$0")/.."
ssh -o ConnectTimeout=8 -p 60022 lenore_remote '
  ps -o etimes=,args= -C gh_string 2>/dev/null | while read et rest; do
    set -- $rest
    [ "$#" -ge 9 ] && echo "PROC|$et|$4|$5|$8|$9"
  done
  for f in higgs_gauge/su2_bt_B/phase1_calib/g_*.out higgs_gauge/su2_bt_B/phase1_grid/g_*.out; do
    [ -s "$f" ] || continue
    grep -q "chi_plaq =" "$f" 2>/dev/null && continue   # finished -> not in-progress
    p=$(grep "# PROGRESS" "$f" 2>/dev/null | tail -1)
    [ -n "$p" ] && echo "PROG|$(basename $f)|$p"
  done
' > su2_bt_B/runs_status.raw 2>/dev/null || true
# --- LOCAL offload (high-k tail) — append PROC + PROGRESS in the same format so the bars show local too ---
{
  ps -o etimes=,args= -C gh_string 2>/dev/null | while read et rest; do
    set -- $rest
    [ "$#" -ge 9 ] && [ "$1" = "build/gh_string" ] && echo "PROC|$et|$4|$5|$8|$9"
  done
  for f in su2_bt_B/phase1_grid_local/g_*.out; do
    [ -s "$f" ] || continue
    grep -q "chi_plaq =" "$f" 2>/dev/null && continue   # finished -> not in-progress
    p=$(grep "# PROGRESS" "$f" 2>/dev/null | tail -1)
    [ -n "$p" ] && echo "PROG|$(basename $f)|$p"
  done
} >> su2_bt_B/runs_status.raw 2>/dev/null || true
echo "runs_status: $(grep -c PROC su2_bt_B/runs_status.raw 2>/dev/null) procs, $(grep -c PROG su2_bt_B/runs_status.raw 2>/dev/null) with progress-line"
