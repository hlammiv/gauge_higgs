#!/usr/bin/env bash
# Pull latest lenore data, regenerate the contour PNG + rebuild the dashboard HTML (ready to republish).
set -u; cd "$(dirname "$0")/.."
bash scripts/su2_bt_phase_contour_refresh.sh >/dev/null 2>&1 || true
bash scripts/su2_bt_runs_status.sh >/dev/null 2>&1 || true
python3 scripts/su2_bt_dashboard_build.py su2_bt_phase_map.png su2_bt_dashboard.html \
  su2_bt_B/phase1_calib su2_bt_B/phase1_grid su2_bt_B/phase1_grid_local su2_bt_B/phase1_grid_hik su2_bt_B/e1_u3 2>&1 | tail -1
