#!/usr/bin/env bash
# loopact_check.sh <old program> <new program> [dir for outputs]: same short runs with both (SU(3) 4-term action on 6^3x4 with measurement, 2T six-link action, plain 2O, Polyakov-loop run), compared with scripts/loopact_cmp.py.
# The new program must give the same lattices (identical PL / final lines) and the same measured values up to rounding (1e-6). Prints the times per sweep (last number of the final line).
set -u; A=$1; B=$2; D=${3:-/tmp/loopact_check_$$}; mkdir -p $D; export OMP_NUM_THREADS=1
P4=0.7311,0.0000,0.0000,0.0000,0.0000,0.2890,0.0000,0.0000,0.0000,0.0000,1.0335,-1.0786,0.0000,0.0000,0.0000,0.0000,0.0000,0.0000,0.0000,0.0000
T2=2.1932,0.3359,0.0000,0.0336,0.0329,0.0227,0.0000,0.0000,0.0000,0.0000,0.0457,-0.0059,0.0000,-0.0517,-0.1425,0.1523,0.0886,0.0000,-0.0081,-0.2533
S1=2.6418,-3.2643,0.4326,1.2210,0.5758,0.2886,0.0000,0.0000,0.0000,0.0000,0.6894,-0.6047,-0.2013,0.2696,-0.4646,0.6546,-1.3930,0.0813,-0.0951,0.9043
M="OC_TOR=4 OC_TORN=4,12,25 OC_GLB=1"
one() { t=$1; e=$2; shift 2; env $e $A "$@" > $D/${t}_a.txt 2>&1 & env $e $B "$@" > $D/${t}_b.txt 2>&1 & wait
  echo "$t: $(python3 scripts/loopact_cmp.py $D/${t}_a.txt $D/${t}_b.txt); ms/sweep $(grep -v '^[TG#P]' $D/${t}_a.txt | tail -1 | awk '{print $NF}') -> $(grep -v '^[TG#P]' $D/${t}_b.txt | tail -1 | awk '{print $NF}')"; }
one S216 "$M" S216 6x4 $P4 0.9864 hot 10 40 7
one S1080 "$M" S1080 6 $P4 0.89 hot 5 20 5
one S108 "$M" S108 6 $S1 0.98 hot 10 40 8
one 2T "$M" 2T 6x8 $T2 0.98 hot 10 60 9
one 2O "$M" 2O 8 1 2.37 hot 10 80 10
one poly "OC_POLY=4" S648 6x4 $P4 0.94 hot 10 40 12
