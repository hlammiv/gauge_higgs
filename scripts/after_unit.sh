#!/usr/bin/env bash
# after_unit.sh <done file> <stage7b_scan arguments...>: continue with these units once the given one is finished
f=$1; shift; until [ -e $f ]; do sleep 10; done; exec bash scripts/stage7b_scan.sh "$@"
