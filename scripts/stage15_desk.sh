#!/usr/bin/env bash
# 6^4 scans on the desktop after the 2O runs; takes unit lists stage15/units_<G>_L6.txt as they appear
until [ -e stage16/desk.done ]; do sleep 20; done
for g in S108 S216 S504 S180 S648; do until [ -e stage15/units_${g}_L6.txt ]; do sleep 20; done; bash scripts/stage15_scan.sh 14 $(cat stage15/units_${g}_L6.txt); done; touch stage15/desk.done
