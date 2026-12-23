#!/usr/bin/env bash
# stage12_after.sh <streams> <threads> <units...>: start the 2O scan when the 2T scan of this machine is finished
until grep -q "all done" stage10/queue.log; do sleep 15; done; exec bash scripts/stage12_scan.sh "$@"
