#!/usr/bin/env python3
"""Full Higgs theory on 12^4 (stage28/w_*): equivalent plain SU(3) coupling from loops of U and from loops of the nearest group elements h."""
import sys, glob, re, numpy as np; sys.path.insert(0, "scripts"); from heff_beq import chi; from oneclu_beq import inv
R = []
for f in glob.glob("stage28/w_*.out"):
    s = open(f).read(); g, k, b = re.search(r"group=(\S+) L=\d+ kappa=(\S+) r=\S+ beta=(\S+)", s).groups(); o = []
    for t in ("ULOOP", "LOOP"):
        W = np.array([l.split()[2:] for l in s.split("\n") if l.startswith(t+" ")], float).reshape(-1, 3, 3); n = len(W)
        for c in ((2, 2), (2, 3)): J = np.array([inv(chi((W.sum(0)-W[i])/(n-1), *c), c) for i in range(n)]); o += [inv(chi(W.mean(0), *c), c), ((n-1)*np.mean((J-J.mean())**2))**.5]
    R.append((g, float(k), float(b), *o))
print("group kappa beta | U: b from 2x2, 2x3 | h: b from 2x2, 2x3")
for r in sorted(R): print("%-6s %4g %5g | %.3f(%.3f) %.3f(%.3f) | %.3f(%.3f) %.3f(%.3f)" % r)
