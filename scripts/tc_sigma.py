#!/usr/bin/env python3
"""T_c / sqrt(sigma) without conversion to b: sqrt(sigma) (stage32/torelon_summary.txt, effective mass at t = 1 or 2) taken to the transition strength s_c with the group's own ln sqrt(sigma) between its measured strengths (straight lines, end pieces extended); errors by 4000 random draws of sqrt(sigma) and s_c.
SC: transition strengths, stage31 + stage32 runs: peaks of poly_fss.py on the largest volume; S108, S648 and S1080 T = 6 by hand from starts on both sides (docs/stage32_tcsigma.md)."""
import re, numpy as np
SC = {"2T": {4: (.955, .004), 6: (1.093, .005)}, "2O": {4: (2.298, .0035), 6: (2.4133, .004)}, "2I": {4: (2.3027, .0025), 6: (2.4317, .007)},
      "S108": {4: (.925, .005), 5: (.985, .008), 6: (1.02, .01)}, "S216": {4: (1.0, .0015), 5: (1.0645, .002)}, "S648": {4: (.92, .01), 5: (1.03, .02), 6: (1.22, .025)}, "S1080": {4: (.9785, .001), 5: (1.008, .0015), 6: (1.036, .004)}}
REF = {2: {4: (.6818, .0035), 5: (.6918, .0029), 6: (.6994, .0050), 8: (.7008, .0034)}, 3: {4: (.6296, .0030), 5: (.6370, .0029), 6: (.6388, .0032), 8: (.6421, .0031)}}   # hep-lat/0307017
X = {}
for l in open("stage32/torelon_summary.txt"):
    m = re.match(r"(\S+) \S+ s (\S+) .*t=1 ([\d.]+)\(([\d.]+)\), t=2 ([\d.]+)\(([\d.]+)\)", l); X.setdefault(m[1], []).append([float(x) for x in m.groups()[1:]])
def merge(a):   # neighbours with nearly the same tension: one point (weighted, moved with the slope of the whole range), else the slope between them is noise
    a = [list(x) for x in a]; i = 0
    while i < len(a)-1:
        if len(a) > 2 and abs(np.log(a[i][1]/a[i+1][1])) < .08:
            p, q = a[i], a[i+1]; o = a[i-1] if i else a[i+2]; w = p[1]**2/p[2]**2; v = q[1]**2/q[2]**2; s = (w*p[0]+v*q[0])/(w+v); n = [s]
            for k in (1, 3):
                sl = np.log(q[k]*p[k]/o[k]**2)/(p[0]+q[0]-2*o[0]); W = np.array([(x[k]/x[k+1])**2 for x in (p, q)]); y = [np.log(x[k])+sl*(s-x[0]) for x in (p, q)]; m = np.exp(W@y/W.sum()); n += [m, m*W.sum()**-.5]
            a[i:i+2] = [n]
        else: i += 1
    return np.array(a)
R = np.random.default_rng(1); chi = {1: 0, 2: 0}; n = 0; dev = {1: [], 2: []}
for g, T in SC.items():
    a = merge(sorted(X[g])); N = 2 if g[0] == "2" else 3
    for t, (sc, es) in T.items():
        o = []
        for k in (1, 2):
            y = np.log(R.normal(a[:, 2*k-1], a[:, 2*k], (4000, len(a)))); s = R.normal(sc, es, 4000); i = np.clip(np.searchsorted(a[:, 0], s)-1, 0, len(a)-2); r = np.arange(4000); f = (s-a[i, 0])/(a[i+1, 0]-a[i, 0]); q = 1/t/np.exp(y[r, i]*(1-f)+y[r, i+1]*f); v, e = np.median(q), (np.percentile(q, 84)-np.percentile(q, 16))/2; w, ew = REF[N][t]; z = (v-w)/np.hypot(e, ew); chi[k] += z*z; dev[k].append((v/w-1, np.hypot(e/w, ew/w))); o.append(f"{v:.3f}({e:.3f}) {100*(v/w-1):+5.1f} % {z:+.1f} sigma")
        n += 1; print(f"{g:6s} T {t} s_c {sc}({es})  t=1: {o[0]}   t=2: {o[1]}   known {w}")
for k in (1, 2): d = np.array(dev[k]); p = d[:, 1]**-2; print(f"t={k}: chi2 {chi[k]:.1f} / {n}, mean deviation {100*(p@d[:, 0]/p.sum()):+.1f}({100*p.sum()**-.5:.1f}) %")
