#!/usr/bin/env bash
# desktop part of stage 10, once the potential jobs are nearly finished (cap 14)
until [ $(ls stage8/*.err 2>/dev/null | wc -l) -ge 52 ] && [ $(ps -o pid= -C orbit_pot_su3 | wc -l) -le 2 ]; do sleep 10; done
exec bash scripts/stage10_scan.sh 1 12 8:160:2.1602 8:80:2.1659 8:40:2.1774 8:20:2.2013 8:120:2.1621 8:60:2.1697 8:28:2.1875 8:15:2.2182 6:8:2.2844 6:10:2.2545 6:12:2.2359 6:15:2.2182 6:20:2.2013 6:28:2.1875 6:40:2.1774 6:60:2.1697 6:80:2.1659 6:120:2.1621 6:160:2.1602 8:3:2.70 8:2.5:2.92 8:2:3.25 8:1.75:3.60 8:1.5:4.00
