until [ -e stage18/mid/done ]; do sleep 3; done
bash scripts/stage18_scan.sh 2 7 S108:3.5:5.2:6:18 S216:3.5:5.7:22:24 S648:3.5:7.6:22:24 S108:2:12:22:24
touch stage18/desk.finished
