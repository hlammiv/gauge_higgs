#!/usr/bin/env python3
"""Equal-weight beta from h_muca_su3 output. h_muca_analyze.py <Np> <b0> files... : ln[W_ord/W_dis](beta) = 0, cut at the minimum of the reweighted P(e) between the phases; jackknife over blocks and seeds."""
import sys, re, numpy as np
Np, b0 = float(sys.argv[1]), float(sys.argv[2]); out = []
for f in sys.argv[3:]:
    s = open(f).read(); D = np.array([l.split()[1:] for l in s.split("\n") if l.startswith("H ")], float); nc = re.search(r"total crossings (\d+)", s)
    if len(D) == 0: continue
    n = int(D[:, 0].max())+1
    def eq(sel):
        A, lw = D[sel, 1], np.log(D[sel, 3])+D[sel, 2]                                   # ln P at b0, with the weight removed
        def r(b, cut): x = lw-(b-b0)*A; x = x-x.max(); p = np.exp(x); return np.log(p[A < cut].sum()+1e-300)-np.log(p[A >= cut].sum()+1e-300)
        lo, hi = b0-1.5, b0+1.5; cut = .35*Np
        for _ in range(60): m = (lo+hi)/2; lo, hi = (m, hi) if r(m, cut) < 0 else (lo, m)
        x = np.exp(lw-(lo-b0)*A-(lw-(lo-b0)*A).max()); eo = (x*A)[A < cut].sum()/x[A < cut].sum(); ed = (x*A)[A >= cut].sum()/x[A >= cut].sum(); return lo, eo/Np, ed/Np
    full = eq(np.ones(len(D), bool)); J = [eq(D[:, 0] != b)[0] for b in range(n)] if n > 1 else [full[0]]; e = np.sqrt((n-1)*np.var(J)) if n > 1 else np.nan
    print(f"{f}: beta_eq = {full[0]:.5f}({e:.5f})  e_ord {full[1]:.4f} e_dis {full[2]:.4f}  crossings {nc[1] if nc else '?'}"); out.append((full[0], e))
if len(out) > 1: b = np.array(out)[:, 0]; print(f"mean over {len(b)} seeds {b.mean():.5f} +- {b.std(ddof=1)/len(b)**.5:.5f}")
