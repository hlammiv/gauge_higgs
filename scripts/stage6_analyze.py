#!/usr/bin/env python3
"""Stage 6 blind extrapolation, rules in docs/stage6_rules.md. stage6_analyze.py <dirs>. Plateau and fit functions as stage3_analyze.py.
Cubic in 1/kappa; drop smallest kappa while chi2/dof > 3 (>= 5 kappas kept); error = fit (+) |cubic-quadratic| (+) |L=12 - L=8| on the same kappas."""
import glob, sys, numpy as np
from collections import defaultdict
D = defaultdict(list)
for d in sys.argv[1:]:
    for f in glob.glob(d + "/s6_*.out"):
        for l in open(f):
            if l.startswith("2I "): r = l.split(); assert float(r[3]) < 1e6; D[int(r[1]), float(r[3])].append((float(r[4]), float(r[5]), float(r[6])))
R = defaultdict(dict)
for (L, k), v in sorted(D.items()):
    v.sort(); best = None; assert len(v) == 7, (L, k)
    for i in range(5):
        b, s = np.array([x[1] for x in v[i:i+3]]), np.array([x[2] for x in v[i:i+3]]); w = s**-2; m = (w*b).sum()/w.sum(); c2 = (((b-m)/s)**2).sum()/2
        if best is None or c2 < best[0]: best = (c2, m, np.hypot(w.sum()**-.5*max(1, c2**.5), np.ptp(b)/2), v[i+1][0])
    print(f"L={L:<2d} k={k:<3g}", " ".join(f"{b:.4f}({s*1e4:.0f})" for e, b, s in v), f" -> {best[1]:.5f}({best[2]:.5f}) chi2/dof={best[0]:.2f} @e={best[3]:.3f}"); R[L][k] = best[1:3]
def fit(p, n):
    k = np.array(sorted(p)); b, s = np.array([p[x] for x in k]).T; A = np.vander(1/k, n, increasing=True)/s[:, None]; C = np.linalg.inv(A.T@A); x = C@A.T@(b/s); dof = len(k)-n; c2 = ((A@x-b/s)**2).sum()/dof
    return x[0], C[0, 0]**.5*max(1, c2**.5), x[1]/x[0], c2, dof
ks = sorted(R[12]); done = False
while len(ks) >= 5:
    F = {(L, n): fit({k: R[L][k] for k in ks}, n) for L in (8, 12) for n in (4, 3)}
    for (L, n), r in F.items(): print(f"kappa>={ks[0]:g} L={L} order {n-1}: b_inf={r[0]:.5f}({r[1]:.5f}) c={r[2]:.3f} chi2/dof={r[3]:.2f} dof={r[4]}")
    q, t, l = F[12, 4], F[12, 3], F[8, 4]; e = np.sqrt(q[1]**2 + (q[0]-t[0])**2 + (q[0]-l[0])**2); ok = q[3] <= 3
    print(f"   => {q[0]:.5f} +- {e:.5f}  [fit {q[1]:.5f}, order {abs(q[0]-t[0]):.5f}, L {abs(q[0]-l[0]):.5f}]", "" if done or not ok else "  <== RESULT BY THE RULE"); done |= ok; ks = ks[1:]
