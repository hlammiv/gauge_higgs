#!/usr/bin/env python3
"""beta = infinity ends from 1/beta_c(kappa) -> 0: spread over fit forms and point sets (8^4 points of stages 19 and 20)."""
import re, numpy as np
P = {}
for l in open("stage20/analysis.txt"):
    m = re.match(r"(\w+) kappa=([\d.]+) .*beta_c=([\d.]+)\(([\d.]+)\)", l)
    if m: P.setdefault(m[1], {})[float(m[2])] = (float(m[3]), float(m[4]))
for l in open("stage19/analysis_L8.txt"):
    m = re.match(r"(\w+) kappa=([\d.]+) .*beta_c=([\d.]+)\(([\d.]+)\)", l)
    if m and 2.4 < float(m[2]) < 3.6: P[m[1]][float(m[2])] = (float(m[3]), float(m[4]))
P["S1080"][3.] = (10.84, .03)   # 6^4, docs/stage13_result.md
P["S108"][2.] = (12.67, .07); SP = {"S108": (1.48, .02), "S216": (1.625, .025), "S648": (1.58, .02), "S1080": (1.64, .02)}
for g, d in P.items():
    out = []
    for name, deg, kmax in (("linear, kappa <= 2", 1, 2.01), ("quadratic, <= 2.5", 2, 2.51), ("quadratic, <= 3", 2, 3.01), ("cubic, <= 3.5", 3, 3.51), ("cubic, <= 3", 3, 3.01)):
        k = np.array(sorted(x for x in d if x <= kmax)); b, e = np.array([d[x] for x in k]).T; y, s = 1/b, e/b**2
        if len(k) < deg+1: continue
        def f(y): r = np.roots(np.polyfit(k-1.6, y, deg, w=1/s)); r = r[abs(r.imag) < 1e-9].real; return r[abs(r).argmin()]+1.6 if len(r) else np.nan
        R = np.random.default_rng(1); c2 = (((np.polyval(np.polyfit(k-1.6, y, deg, w=1/s), k-1.6)-y)/s)**2).sum(); out.append((f(y), np.nanstd([f(y+s*R.normal(size=len(y))) for _ in range(400)]), name, c2, len(k)-deg-1))
    print(g, "spin model %.3f(%.3f)"%SP[g]); [print("   %-20s %.3f(%.3f) chi2 %.1f / %d"%(n, a, s, c, m)) for a, s, n, c, m in out]
