#!/usr/bin/env bash
set -u; cd "$(dirname "$0")/.."
rsync -a -q -e "ssh -p 60022" lenore_remote:higgs_gauge/su2_bt_B/phase1_calib/ su2_bt_B/phase1_calib/ 2>/dev/null || true
rsync -a -q -e "ssh -p 60022" lenore_remote:higgs_gauge/su2_bt_B/phase1_grid/  su2_bt_B/phase1_grid/  2>/dev/null || true
rsync -a -q -e "ssh -p 60022" lenore_remote:higgs_gauge/su2_bt_B/phase1_grid_hik/ su2_bt_B/phase1_grid_hik/ 2>/dev/null || true
python3 scripts/su2_bt_phase_contour.py su2_bt_phase_map.png su2_bt_B/phase1_calib su2_bt_B/phase1_grid su2_bt_B/phase1_grid_local su2_bt_B/phase1_grid_hik su2_bt_B/e1_u3 2>&1 | tail -1
