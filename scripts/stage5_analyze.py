#!/usr/bin/env python3
"""Stage 5: loops at matched coupling vs pure 2T. Rules: docs/stage4_5_rules.md. stage5_analyze.py <dir>"""
import glob, re, sys, numpy as np
from collections import defaultdict
D = defaultdict(list); BC = {8: (2.2844, 3e-4), 12: (2.2359, 2e-4), 20: (2.2013, 1e-4), 40: (2.17743, 8e-5), 80: (2.16583, 4.2e-4)}; EB = 2e-4
for f in sorted(glob.glob(sys.argv[1] + "/s5_*.out")):
    m = re.search(r"s5_k(\w+)_b([\d.]+)_s", f); d = {}
    for l in open(f):
        t = l.split()
        if t and t[0] in ("full", "proj"): d[t[0], int(t[1]), int(t[2])] = np.array(t[3:], float)
    if d: D[m[1], float(m[2])].append(d)
OBS = {"proj W11": lambda g: g("proj", 1, 1), "proj W12": lambda g: g("proj", 1, 2), "proj W22": lambda g: g("proj", 2, 2),
       "full chi22": lambda g: -np.log(g("full", 2, 2)*g("full", 1, 1)/g("full", 1, 2)**2)}
def val(k, b, ob):   # jackknife over the bins of all seeds; pure links are their own projection
    ds = D[k, b]; key = lambda t, r, q: ("full" if k == "inf" else t, r, q); c = lambda t, r, q: np.concatenate([d[key(t, r, q)] for d in ds])
    n = len(c("full", 1, 1)); J = np.array([OBS[ob](lambda *a: np.delete(c(*a), i).mean()) for i in range(n)]); return OBS[ob](lambda *a: c(*a).mean()), np.sqrt((n-1)*J.var())
bs = sorted({b for _, b in D}); tot = out = 0
for ob in OBS:
    P = {b: val("inf", b, ob) for b in bs if D.get(("inf", b))}
    for b in bs:
        ks = [k for k in BC if D.get((str(k), b))]
        if b not in P or len(ks) < 4: continue
        nb = [x for x in P if (x < 2.15) == (b < 2.15) and x != b]; n = min(nb, key=lambda x: abs(x-b)) if nb else None; dO = (P[n][0]-P[b][0])/(n-b) if n else 0
        y, s = np.array([val(str(k), b, ob) for k in ks]).T; s = np.hypot(s, dO*b*np.array([BC[k][1]/BC[k][0] for k in ks])); A = np.vander(1/np.array(ks, float), 3, increasing=True)/s[:, None]
        C = np.linalg.inv(A.T@A); x = C@A.T@(y/s); c2 = ((A@x-y/s)**2).sum()/max(1, len(ks)-3); e = np.sqrt(C[0, 0]*max(1, c2) + P[b][1]**2 + (dO*b*EB/2.15458)**2); z = (x[0]-P[b][0])/e; tot += 1; out += abs(z) > 2
        print(f"{ob:10s} bH={b:.1f} pure {P[b][0]:.5f}({P[b][1]:.5f})  k->inf {x[0]:.5f} diff/err {z:+.1f} chi2/dof {c2:.1f} | rel. diff at k:", " ".join(f"{k}:{(v/P[b][0]-1)*100:+.2f}%" for k, v in zip(ks, y)))
print(f"outside 2 sigma: {out} of {tot}")
