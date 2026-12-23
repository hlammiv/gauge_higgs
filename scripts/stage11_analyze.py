#!/usr/bin/env python3
"""Stage 11: 2I with a potential against the locked model, 8^3x16. Rules: docs/stage11_plan.md"""
import glob, numpy as np
def rd(f): t = [l for l in open(f) if l.strip() and l[0] not in "#A"][-1].split(); return [float(x) for x in t[1:]]
E = ["0.064", "0.078", "0.091", "0.105"]; K = [8, 20, 40]; Rr = [3, 10, 30, 100, 300]
for k in K:
    lock = {e: rd([f for d in ("stage6", "stage6_len", "stage6_lor") for f in glob.glob(f"{d}/s6_L8_k{k}_e{e}.out")][0]) for e in ["0.064", "0.078", "0.091", "0.105"]}; D = []
    for r in Rr:
        E = ["0.064", "0.078", "0.091", "0.105"][:4 if r <= 30 else 3]
        p = {e: rd(f"stage11/s11_L8_k{k}_r{r}_e{e}.out") for e in E}; d = np.array([p[e][4]-lock[e][4] for e in E]); s = np.array([np.hypot(p[e][5], lock[e][5]) for e in E])
        ok = np.array([p[e][10]-p[e][9] > .03 for e in E]); n = ok.sum(); m, em = d[ok].mean(), max(np.sqrt((s[ok]**2).sum())/n, d[ok].std(ddof=1)/n**.5)   # points without two phases in the box (slices all alike) are left out: amendment, see stage11_result.md
        D.append((m, em)); print("   no slab at e0 =", [e for e, o in zip(E, ok) if not o]) if n < len(E) else None; print(f"kappa={k} r={r:2d} Delta={m:+.5f}({em:.5f})  per e0 {d.round(4)} err {s.round(4)}  V={p['0.078'][15]}")
    y, e = np.array(D).T; u = 1/np.array(Rr)
    for lab, i in (("all r", slice(None)), ("r>=10", slice(1, None)), ("r>=30", slice(2, None)), ("r>=100", slice(3, None))):
        A = np.vander(u[i], 2, increasing=True)/e[i, None]; C = np.linalg.inv(A.T@A); x = C@A.T@(y[i]/e[i]); n = len(u[i])-2; c2 = ((A@x-y[i]/e[i])**2).sum()/n if n else 0; print(f"   {lab}: Delta(r->inf) = {x[0]:+.5f}({C[0,0]**.5:.5f})  {x[0]/C[0,0]**.5:+.1f} sigma, chi2/dof {c2:.1f}")
print("wrong-orbit start minus normal start, in sigma: b, plaq, W, V")
for k in (8, 40):
    for r in Rr[:3]:
        a, b = rd(f"stage11/s11w_L8_k{k}_r{r}_e0.078.out"), rd(f"stage11/s11_L8_k{k}_r{r}_e0.078.out"); print(k, r, " ".join(f"{a[i]:.5f}/{b[i]:.5f} ({(a[i]-b[i])/np.hypot(a[i+1], b[i+1]):+.1f})" for i in (4, 7, 12, 15)))
