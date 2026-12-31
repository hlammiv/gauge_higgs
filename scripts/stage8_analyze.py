#!/usr/bin/env python3
"""Stage 8: shift of beta_c by the potential, by integrating kappa (<V>_ord - <V>_dis) over r. Rules: docs/stage8_plan.md"""
import numpy as np
R = [30, 50, 100, 200, 400, 1000]
def rd(k, r, s): t = open(f"stage8/p8_shift_k{k}_r{r}_{s}.out").read().strip().split("\n")[-1].split(); return [float(t[i]) for i in (6, 11, 12, 14)]
for k in (12, 20, 40):
    A = {s: np.array([rd(k, r, s) for r in R]) for s in ("cold", "hot")}; o, d = A["cold"], A["hot"]; r = np.array(R, float); u = 1/r
    ok = (o[:, 0] > .9) & (d[:, 0] < .5); D = 6*(o[-1, 0]-d[-1, 0]); y = r**2*(o[:, 1]-d[:, 1]); e = r**2*np.sqrt(o[:, 2]**2+d[:, 2]**2+(6e-7)**2)   # 6e-7: V is printed to 6 digits; DeltaE = <A>_dis - <A>_ord per site > 0
    print(f"kappa={k}: stays in phase {ok.tolist()}  plaq ord {o[:,0].round(4).tolist()} dis {d[:,0].round(4).tolist()}\n   near-orbit min ord/dis per r:", [f"{a:.3f}/{b:.3f}" for a, b in zip(o[:, 3], d[:, 3])], "\n   r^2 dV:", [f"{a:.3f}({b:.3f})" for a, b in zip(y, e)])
    for n in (1, 2, 3):   # int_r^inf dV dr' = int_0^{1/r} y du
        P = np.arange(n); M = (u[ok, None]**P)/e[ok, None]; C = np.linalg.inv(M.T@M); h = C@M.T@(y[ok]/e[ok]); c2 = ((M@h-y[ok]/e[ok])**2).sum()/max(1, ok.sum()-n)
        out = []
        for rr in R: v = (1/rr)**(P+1.)/(P+1); out.append(f"r={rr}: {-k*(v@h)/D:+.5f}({k*np.sqrt(v@C@v)/D:.5f})")
        print(f"   {n} terms chi2/dof {c2:.1f}  beta_c(r)-beta_c(locked):", " ".join(out))
