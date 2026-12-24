#!/usr/bin/env python3
"""Equivalent plain SU(3) coupling b of the one-link cluster action from chi(2,2) and chi(2,3), 12^4, errors from 10 blocks; history of a first/last block."""
import sys, glob, re, numpy as np; sys.path.insert(0, "scripts"); from heff_beq import chi, T
B, C = T[3]; ok = B >= 4.4
def inv(v, c): return float(np.interp(-v, -C[c][ok], B[ok])) if v > 0 else np.nan
R = []
for f in glob.glob("stage28/l_*.out"):
    s = open(f).read()
    if "LOOP 9" not in s: continue
    g, k, b = re.search(r"group=(\S+) L=\d+ kappa=(\S+) r=\S+ beta=(\S+)", s).groups(); W = np.array([l.split()[2:] for l in s.split("\n") if l.startswith("LOOP")], float).reshape(-1, 3, 3); n = len(W); o = []
    for c in ((2, 2), (2, 3)): v = inv(chi(W.mean(0), *c), c); J = np.array([inv(chi((W.sum(0)-W[i])/(n-1), *c), c) for i in range(n)]); o += [v, ((n-1)*np.mean((J-J.mean())**2))**.5]
    ts = [float(l.split()[2]) for l in s.split("\n") if l.startswith("TS")]; R.append((g, float(k), float(b), *o, ts[0], ts[-1]))
print("group kappa beta | b from 2x2, from 2x3 | a first -> last")
for r in sorted(R): print("%-6s %4g %5g | %.3f(%.3f) %.3f(%.3f) | %.3f -> %.3f" % r)
