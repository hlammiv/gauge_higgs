#!/usr/bin/env bash
# chain.sh <name> <group> <L> <couplings> <strength> <therm> <sweeps per part> <parts> <seed> <smearing a,b,c>
# One Markov chain in parts; every part writes stage43/<name>_p<k>.out (20 blocks) and leaves the lattice in stage43/<name>.cfg.<k>. Can be stopped and called again: finished parts are skipped.
set -u; O=stage43; n=$1; export OMP_NUM_THREADS=1; st=hot; th=$6
for k in $(seq 1 $8); do
  f=$O/${n}_p$k
  if [ ! -e $f.done ]; then
    OC_SAVE=$f.new OC_TOR=4 OC_TORN=${10} OC_GLB=1 build/la/heff $2 $3 $4 $5 $st $th $7 $(($9*100+k)) > $f.out 2> $f.err && mv $f.new $O/$n.cfg.$k && touch $f.done || exit 1
    [ $k -gt 1 ] && rm -f $O/$n.cfg.$((k-1))
  fi
  st=$O/$n.cfg.$k; th=0; [ $k -lt $8 ] && [ ! -e $O/${n}_p$((k+1)).done ] && [ ! -s $st ] && { echo "$n: lattice after part $k missing" >&2; exit 1; }
done
exit 0
