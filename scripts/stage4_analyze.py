#!/usr/bin/env python3
"""Stage 4: beta_c(kappa, r) from orbit_pot runs vs the locked values. Rules: docs/stage4_5_rules.md. stage4_analyze.py <dirs...>"""
import glob, sys, numpy as np
from collections import defaultdict
def plateau(v):
    v = sorted(v); best = None
    for i in range(len(v)-2):
        b, s = np.array(v[i:i+3])[:, 1:3].T; w = s**-2; m = (w*b).sum()/w.sum(); c2 = (((b-m)/s)**2).sum()/2
        if best is None or c2 < best[0]: best = (c2, m, np.hypot(w.sum()**-.5*max(1, c2**.5), np.ptp(b)/2))
    return best and best[1:]
def load(ds, pre):
    D = defaultdict(list)
    for d in ds:
        for f in glob.glob(f"{d}/{pre}_*.out"):
            for l in open(f):
                if l.startswith('2T'): r = l.split(); D[(int(r[1]), float(r[3])) + ((float(r[15]),) if len(r) > 15 else ())].append((float(r[4]), float(r[5]), float(r[6]), float(r[11])-float(r[10])) + ((float(r[16]), float(r[17])) if len(r) > 16 else ()))
    return D
def ex(x, y, s, line):   # value at x=0 of the exact quadratic; line = the two points nearest x=0
    x, y, s = map(np.array, (x, y, s)); c = np.linalg.inv(np.vander(x, 3, increasing=True))[0]; q = c@y; a, b = line
    l = (y[a]*x[b]-y[b]*x[a])/(x[b]-x[a]); return q, np.hypot(np.sqrt(((c*s)**2).sum()), q-l)
LK = {k: plateau(v) for k, v in load(["stage3a", "stage3a_lor", "stage3b", "stage3c", "stage3c_len"], "s3").items() if len(v) == 7}
P = load(sys.argv[1:], "s4"); U = load(sys.argv[1:], "s4u"); R = {}
for k, v in sorted(P.items()):
    p = plateau(v); v.sort(); m = [x for x in v if abs(x[0]-.25) < 1e-6]; u = U.get(k) if k[0] == 8 else None
    print(f"L={k[0]} k={k[1]:g} r={k[2]:g}", " ".join(f"{x[0]:.2f}:{x[1]:.4f}{'' if x[3] > .15 else '*'}" for x in v), end="  ")
    if p and len(v) == 5: R[k] = (p[0]-LK[k[:2]][0], np.hypot(p[1], LK[k[:2]][1])); print(f"-> {p[0]:.5f}({p[1]:.5f}) Delta={R[k][0]:+.5f}({R[k][1]:.5f})", end="  ")
    if m: print(f"V2={m[0][4]:.4f}", end=" ")
    if u: print(f"U(1)-start V2={u[0][4]:.4f}({u[0][5]:.4f}) b={u[0][1]:.4f}", end="")
    print()
for L in (8, 12):
    for k in (8., 20., 40.):
        q = [R.get((L, k, r)) for r in (3., 10., 30.)]
        if all(q): e = ex([1/3, .1, 1/30], *zip(*q), (1, 2)); print(f"A  L={L} k={k:g}: Delta(r->inf) = {e[0]:+.5f}({e[1]:.5f})  {e[0]/e[1]:+.1f} sigma")
    for r in (3., 10., 30.):
        q = [R.get((L, k, r)) for k in (8., 20., 40.)]
        if all(q): e = ex([1/8, .05, .025], *zip(*q), (1, 2)); print(f"B  L={L} r={r:g}: Delta(k->inf) = {e[0]:+.5f}({e[1]:.5f})  {e[0]/e[1]:+.1f} sigma")
