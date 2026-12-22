#!/usr/bin/env python3
"""Stage 2: plateau beta_c(kappa) from mixed-phase runs, then beta_c = b_inf (1 + c/kappa + d/kappa^2).
Plateau rule (target-blind): the 3 consecutive e0 with smallest chi2/dof about their mean; error = stat * max(1, sqrt(chi2/dof)) (+) half the plateau spread.
('*' marks time-averaged slab contrast <= 0.15. It is printed only: the slab drifts during a run, which washes the
average out, so it is NOT a phase test. An earlier version cut on it; dropped 2026-12-21 before any fit existed.)"""
import glob, sys, numpy as np
from collections import defaultdict
exact = {2: 0.5*np.log(1+2**.5), 3: 2/3*np.log(1+3**.5), 4: np.log(1+2**.5)}
D = defaultdict(list)
for f in [g for d in sys.argv[1:] for g in glob.glob(d + "/s2_*.out")]:
    for l in open(f):
        if l[:1].isdigit():
            r = list(map(float, l.split())); D[int(r[1]), int(r[0]), r[3]].append((r[4], r[5], r[6], r[11]-r[10]))
R = defaultdict(list)
for (L, q, k), v in sorted(D.items()):
    v.sort(); best = None
    print(f"L={L} q={q} k={k:<4}", " ".join(f"{e:.2f}:{b:.4f}{'' if c > .15 else '*'}" for e, b, s, c in v), end="  ")
    for i in range(len(v) - 2):
        w = v[i:i+3]
        b, s = np.array([x[1] for x in w]), np.array([x[2] for x in w]); m = np.average(b, weights=s**-2)
        c2 = np.sum(((b-m)/s)**2) / 2
        if best is None or c2 < best[0]: best = (c2, m, np.hypot(np.sum(s**-2)**-.5*max(1, c2**.5), np.ptp(b)/2), w[1][0])
    if best: print(f"-> {best[1]:.4f}({best[2]:.4f}) chi2/dof={best[0]:.1f} @e={best[3]:.2f}"); R[L, q].append((k, best[1], best[2]))
    else: print("-> no plateau")
print("\nFITS (exact value printed only for comparison)")
for (L, q), p in sorted(R.items()):
    k, b, s = np.array(p).T
    for kmin in (1.5, 2):
        m = k >= kmin; n = m.sum()
        if n < 4: continue
        A = np.vander(1/k[m], 3, increasing=True)/s[m, None]; cov = np.linalg.inv(A.T@A); x = cov@A.T@(b[m]/s[m])
        c2 = np.sum((A@x - b[m]/s[m])**2); e = cov[0, 0]**.5*max(1, (c2/(n-3))**.5)
        print(f"L={L} q={q} kmin={kmin}: b_inf={x[0]:.4f}({e:.4f}) c={x[1]/x[0]:.3f} [1/q^2={1/q**2:.3f}] chi2/dof={c2/(n-3):.1f}"
              f"  exact={exact[q]:.4f} diff={(x[0]/exact[q]-1)*100:+.2f}% {(x[0]-exact[q])/e:+.1f}s")
