export OS_PROF=1 OMP_NUM_THREADS=1
one() { IFS=: read g st s ks <<< "$1"; nice -n 19 build/orbit_spin_su3 $g 6 $ks $st 500 1000 $s > stage18/mid/${g}_${st}_s$s.out 2>&1; }
export -f one
UP=1.40,1.45,1.50,1.55,1.60,1.65,1.70,1.75,1.80; DN=1.80,1.75,1.70,1.65,1.60,1.55,1.50,1.45,1.40
for g in S216 S648; do for s in 1 2; do echo $g:hot:$s:$UP; echo $g:cold:$s:$DN; echo $g:slab:$s:1.60; echo $g:slab:1$s:1.65; done; done | xargs -P 13 -I{} bash -c 'one {}'
touch stage18/mid/done
