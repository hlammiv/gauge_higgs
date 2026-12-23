#!/usr/bin/env python3
"""Second blind Sigma(1080) prediction (docs/stage7_rules.md, last section). stage7b_analyze.py : uses stage7/ (first scan) and stage7b/."""
import re, os, numpy as np
ks = [8, 10, 12, 15, 20, 28, 40, 60, 80, 120, 160]; b0, N, dG, C2 = 9., 3, 8, 18; t = 3*np.log(1080); star = {5: 5.5, 6: 5.2, 8: 4.7, 12: 4.4}; res = {}
for L in (6, 8):
    c = 2*np.sin(np.pi*np.arange(L)/L); k2 = (c[:, None, None, None]**2+c[None, :, None, None]**2+c[None, None, :, None]**2+c[None, None, None, :]**2).ravel(); q = k2*b0*dG/(4*N*C2); U, Y, S, runs = [], [], [], {}
    for pre in ("stage7/s7", "stage7b/s7b"):
        for k in [5, 6]+ks:
            f = f"{pre}_L{L}_k{k}.out"
            if not os.path.exists(f[:-4]+".done"): continue
            s = open(f).read(); m = re.search(r"I=([\d.]+)\(([\d.]+)\).*DeltaE=([\d.]+)", s); r = re.search(r"Gaussian \[(.*?)\] \+- \[(.*?)\]", s, re.S); u = np.linspace(.3, 1, 8)/k; new = "7b" in pre
            g = np.array([1.5*dG*(q/(1+q*v)).mean() for v in u]); ok = u <= .125+1e-9; U += list(u[ok]); Y += list(((np.array(r[1].split(), float)-1)*g)[ok]); S += list((np.hypot(np.array(r[2].split(), float), 0 if new else 3e-4)*g)[ok])
            bs = float(re.search(r"betastar=([\d.]+)", s)[1]) if new else star.get(k, 4.2); gp = None
            rf = f"{pre}".replace("s7b", "ref").replace("s7", "ref") if new else "stage7/ref"; rf += f"_L{L}_k{k}.txt"
            if os.path.exists(rf): x = re.search(r"first ([\d.]+) gaps ([\d.]+) ([\d.]+) ([\d.]+)", open(rf).read()); gp = [float(v) for v in x.groups()] if x else None
            if k in ks: runs.setdefault(k, []).append((float(m[1]), float(m[2]), float(m[3]), bs, gp))
    U, Y, S = map(np.array, (U, Y, S)); us = U.max()
    def fit(n):
        P = np.arange(1, n+1); A = (U[:, None]/us)**P/S[:, None]; C = np.linalg.pinv(A.T@A, rcond=1e-15); h = C@A.T@(Y/S); return h, C, ((A@h-Y/S)**2).sum()/(len(U)-n)
    c2s = [fit(n)[2] for n in range(1, 16)]; n = next((i+1 for i, v in enumerate(c2s[:14]) if v < 1.5), 14); print(f"L={L} {len(U)} integrand values; chi2/dof by terms:", " ".join(f"{v:.2f}" for v in c2s[:10]), "used", n)
    def KK(k, n): h, C, x2 = fit(n); P = np.arange(1, n+1); v = us*(1/k/us)**(P+1.)/(P+1); return 1.5*dG*np.log1p(q/k).mean()+v@h, np.sqrt(v@C@v*max(1, x2))
    for k in sorted(runs):
        (K, s), (Kb, _) = KK(k, n), KK(k, n+1); sK = np.hypot(s, K-Kb); est = []
        for I, sI, D, bs, gp in runs[k]:
            R = t+K-I; x, sl = R/D, D
            if gp:
                h = gp[0]-bs; P = np.polyint(np.polyfit([0, .5*h, h], gp[1:], 2))
                for _ in range(50): x -= (np.polyval(P, x)-R)/np.polyval(np.polyder(P), x)
                sl = np.polyval(np.polyder(P), x)
            elif abs(x) > .02: print("   needs gap correction:", L, k, bs, x)
            est.append((bs+x, sI/sl, sl))
        b, e, sl = np.array(est).T; w = e**-2.; m = (w*b).sum()/w.sum(); res[L, k] = (m, np.hypot(w.sum()**-.5, sK/sl[-1])); print(f"  L={L} kappa={k:<3d} K={K:.5f}({s:.5f},{abs(K-Kb):.5f}) beta_c={m:.5f}({res[L,k][1]:.5f})", " runs:", " ".join(f"{x:.5f}({y:.5f})" for x, y in zip(b, e)))
def ex(kk, m):
    b, s = np.array([res[8, k] for k in kk]).T; A = np.vander(1/np.array(kk, float), m, increasing=True)/s[:, None]; C = np.linalg.inv(A.T@A); x = C@A.T@(b/s); c2 = ((A@x-b/s)**2).sum()/(len(kk)-m); return x[0], C[0, 0]**.5*max(1, c2**.5), x[1]/x[0], c2
cm = [k for k in ks if (6, k) in res and (8, k) in res]; d = np.array([res[8, k][0]-res[6, k][0] for k in cm]); w = np.array([res[8, k][1]**2+res[6, k][1]**2 for k in cm])**-1; sh = (w*d).sum()/w.sum(); print(f"mean 8^4-6^4 shift {sh:+.5f}({w.sum()**-.5:.5f})")
kk = [k for k in ks if (8, k) in res]; done = False
while len(kk) >= 7:
    a, b, c = ex(kk, 5), ex(kk, 4), ex(kk, 3); e = np.sqrt(a[1]**2+(a[0]-b[0])**2+sh**2); ok = a[3] <= 3
    print(f"kappa>={kk[0]}: quartic {a[0]:.5f} +- {e:.5f} [fit {a[1]:.5f}, |quartic-cubic| {abs(a[0]-b[0]):.5f}, L {abs(sh):.5f}] c={a[2]:.3f}; chi2/dof quartic {a[3]:.2f} cubic {b[3]:.2f} quadratic {c[3]:.2f}; cubic {b[0]:.5f}", "<== RESULT BY THE RULE" if ok and not done else ""); done |= ok; kk = kk[1:]
