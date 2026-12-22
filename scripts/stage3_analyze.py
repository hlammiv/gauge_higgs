#!/usr/bin/env python3
"""Stage 3 beta_c(kappa) and extrapolation. Rule fixed in docs/stage2_result.md before any data. stage3_analyze.py <dir...>
Plateau: 3 consecutive e0 with smallest chi2/dof (as Stage 2). '*' = time-averaged slab contrast <= 0.15 (printed only)."""
import glob, os, sys, numpy as np
GRP = os.environ.get("GRP", "2T")   # GRP=2I for Stage 6
from collections import defaultdict
D = defaultdict(list)
for d in sys.argv[1:]:
    for f in glob.glob(d + "/s3_*.out"):
        for l in open(f):
            if l.startswith(GRP): r = l.split(); D[int(r[1]), float(r[3])].append((float(r[4]), float(r[5]), float(r[6]), float(r[11])-float(r[10])))
R = defaultdict(list)
for (L, k), v in sorted(D.items()):
    v.sort(); best = None
    for i in range(len(v)-2):
        b, s = np.array([x[1] for x in v[i:i+3]]), np.array([x[2] for x in v[i:i+3]]); w = s**-2; m = (w*b).sum()/w.sum(); c2 = (((b-m)/s)**2).sum()/2
        if best is None or c2 < best[0]: best = (c2, m, np.hypot(w.sum()**-.5*max(1, c2**.5), np.ptp(b)/2), v[i+1][0])
    print(f"L={L} k={k:<4g}", " ".join(f"{e:.2f}:{b:.4f}{'' if c > .15 else '*'}" for e, b, s, c in v), f" -> {best[1]:.5f}({best[2]:.5f}) chi2/dof={best[0]:.1f} @e={best[3]:.2f}" if best else "  incomplete", "" if len(v) == 7 else f" [{len(v)}/7]")
    if best and len(v) == 7: R[L].append((k, best[1], best[2]))
def fit(p, n):
    k, b, s = np.array(p).T
    if len(k) < n: return None
    A = np.vander(1/k, n, increasing=True)/s[:, None]; C = np.linalg.inv(A.T@A); x = C@A.T@(b/s); dof = len(k)-n
    c2 = ((A@x-b/s)**2).sum()/dof if dof else np.nan
    return x[0], C[0, 0]**.5*(max(1, c2**.5) if dof else 1), x[1]/x[0], c2, dof
for L, p in sorted(R.items()):
    for name, cut in (("all", lambda k: True), ("no k=3", lambda k: k != 3), ("no k=20", lambda k: k != 20), ("no 3,20", lambda k: k not in (3, 20))):
        for n in (4, 3, 2):
            r = fit([x for x in p if cut(x[0])], n)
            if r and r[4] > 0: print(f"L={L} {name:8s} order {n-1}: b_inf={r[0]:.5f}({r[1]:.5f}) c={r[2]:.3f} chi2/dof={r[3]:.1f} dof={r[4]}")
