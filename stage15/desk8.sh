until [ -e stage15/desk.done ]; do sleep 10; done; bash scripts/stage15_scan.sh 14 $(cat stage15/units_S648_L8desk.txt)
