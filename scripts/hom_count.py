#!/usr/bin/env python3
"""D = |Hom(Z^4,H)|/|H| (commuting quadruples / order), the ordered-phase weight on T^4, for 2T, 2O, 2I."""
import numpy as np, itertools
def mul(a, c):
    w,x,y,z = np.moveaxis(a,-1,0); W,X,Y,Z = np.moveaxis(c,-1,0)
    return np.stack([w*W-x*X-y*Y-z*Z, w*X+x*W+y*Z-z*Y, w*Y-x*Z+y*W+z*X, w*Z+x*Y-y*X+z*W], -1)
p = (1+5**.5)/2; T = [np.eye(4)[i]*s for i in range(4) for s in (1,-1)] + [np.array(s)/2 for s in itertools.product((1,-1), repeat=4)]
def even(q): return sum(q[i] > q[j] for i in range(4) for j in range(i+1, 4)) % 2 == 0
O = T + [np.eye(4)[i]*a/2**.5 + np.eye(4)[j]*b/2**.5 for i in range(4) for j in range(i+1, 4) for a in (1,-1) for b in (1,-1)]
I = T + [np.array([(p*a/2, b/2, c/(2*p), 0)[q[k]] for k in range(4)]) for q in itertools.permutations(range(4)) if even(q) for a in (1,-1) for b in (1,-1) for c in (1,-1)]
for n, g in (("2T", T), ("2O", O), ("2I", I)):
    g = np.array(g); P = mul(g[:,None], g[None]); d = np.einsum('abi,ci->abc', P, g).max(-1); assert np.allclose(d, 1)
    C = np.abs(P - P.transpose(1,0,2)).max(-1) < 1e-9; tot = 0
    for a in range(len(g)):
        c = np.flatnonzero(C[a]); S = C[np.ix_(c, c)].astype(int); tot += np.trace(S@S@S)  # triples b,c,d mutually commuting: sum S_bc S_cd S_db
    print(n, len(g), "classes", C.sum()/len(g), "D =", tot/len(g))
