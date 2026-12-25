#!/usr/bin/env python3
"""loopact runs: plaquette history, chi(2,2), chi(2,3) and equivalent plain SU(3) / SU(2) coupling (12^4 reference table).  loopact_beq.py <files>"""
import sys, numpy as np; sys.path.insert(0, "scripts"); from heff_beq import chi, T
def inv(v, c): ok = B >= (4.4 if N == 3 else 1.8); return float(np.interp(-v, -C[c][ok], B[ok])) if v > 0 else np.nan
for f in sys.argv[1:]:
    s = open(f).read().split("\n"); N = 2 if 'group=2' in "\n".join(s) else 3; B, C = T[N]; ts = [1-float(l.split()[2])/6 for l in s if l.startswith("TS")]; W = [l.split()[2:] for l in s if l.startswith("LOOP")]; o = ""
    if len(W) == 10:
        W = np.array(W, float).reshape(-1, 3, 3); n = 10
        for c in ((2, 2), (2, 3)): v = chi(W.mean(0), *c); J = np.array([[x := chi((W.sum(0)-W[i])/(n-1), *c), inv(x, c)] for i in range(n)]); e = ((n-1)*((J-J.mean(0))**2).mean(0))**.5; o += " chi%d%d %.3f(%.3f) b %.3f(%.3f)" % (*c, v, e[0], inv(v, c), e[1])
    print(f.split("/")[-1][:-4].ljust(22), "plaq", " ".join("%.3f" % x for x in ts), "|", o)
