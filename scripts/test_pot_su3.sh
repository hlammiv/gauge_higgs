#!/usr/bin/env bash
# jumps on/off comparison: test_pot_su3.sh <kappa> <r> <beta> <seed offset> <meas>
D=$(mktemp -d); for s in 1 2 3; do (timeout 118 build/orbit_pot_su3 2 2 $1 $2 $3 hot 600 $5 $((4000+$4+s)) 2>>$D/err | tail -1 > $D/jump$s)& (OP_NOJUMP=1 timeout 118 build/orbit_pot_su3 2 2 $1 $2 $3 hot 600 $5 $((5000+$4+s)) 2>>$D/err | tail -1 > $D/nojump$s)& done; wait; cat $D/err $D/jump* $D/nojump*
python3 - $D <<'P'
import sys,glob,numpy as np
o={}
for t in ("jump","nojump"):
    r=[open(f).read().split() for f in sorted(glob.glob(f"{sys.argv[1]}/{t}*"))]; o[t]=[]
    for i in (6,9,11):
        v=np.array([float(x[i]) for x in r]); e=np.array([float(x[i+1]) for x in r]); w=e**-2.; m=(w*v).sum()/w.sum(); c=((v-m)**2*w).sum()/(len(v)-1); o[t].append((m,w.sum()**-.5*max(1,c**.5)))
for n,a,b in zip(("plaq","hop","V"),o["jump"],o["nojump"]): print(n,"%.5f(%.5f) %.5f(%.5f) %.1f sigma"%(*a,*b,(a[0]-b[0])/np.hypot(a[1],b[1])))
P
