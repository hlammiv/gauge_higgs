#!/usr/bin/env python3
"""Stage 7 (docs/stage7_rules.md with both amendments). stage7_analyze.py [dir=stage7]"""
import re, sys, numpy as np
d = sys.argv[1] if len(sys.argv) > 1 else "stage7"; ks = [5, 6, 8, 12, 20, 40, 80]; b0, N, dG, C2 = 9., 3, 8, 18; t = 3*np.log(1080)
star = {5: 5.5, 6: 5.2, 8: 4.7, 12: 4.4}; res, old = {}, {}
for L in (6, 8):
    c = 2*np.sin(np.pi*np.arange(L)/L)**1; k2 = (c[:, None, None, None]**2+c[None, :, None, None]**2+c[None, None, :, None]**2+c[None, None, None, :]**2).ravel(); q = k2*b0*dG/(4*N*C2)
    U, Y, S, info = [], [], [], {}
    for k in ks:
        s = open(f"{d}/s7_L{L}_k{k}.out").read(); m = re.search(r"I=([\d.]+)\(([\d.]+)\).*DeltaE=([\d.]+)", s); r = re.search(r"Gaussian \[(.*?)\] \+- \[(.*?)\]", s, re.S); u = np.linspace(.3, 1, 8)/k
        g = np.array([1.5*dG*(q/(1+q*v)).mean() for v in u]); U += list(u); Y += list((np.array(r[1].split(), float)-1)*g); S += list(np.hypot(np.array(r[2].split(), float), 3e-4)*g)
        km = re.search(r"\+1 term ([\d.]+)\(.*?\+2 terms ([\d.]+)\(([\d.]+)\)", s); f = open(f"{d}/ref_L{L}_k{k}.txt").read(); gp = re.search(r"first ([\d.]+) gaps ([\d.]+) ([\d.]+) ([\d.]+)", f)
        info[k] = (float(m[1]), float(m[2]), float(m[3]), [float(x) for x in gp.groups()] if gp else None, *(float(x) for x in km.groups()))
    U, Y, S = map(np.array, (U, Y, S)); us = U.max()
    def fit(n):
        P = np.arange(1, n+1); A = (U[:, None]/us)**P/S[:, None]; C = np.linalg.pinv(A.T@A, rcond=1e-15); h = C@A.T@(Y/S); return h, C, ((A@h-Y/S)**2).sum()/(len(U)-n)
    c2s = {n: fit(n)[2] for n in range(1, 16)}; n = next((n for n in range(1, 15) if c2s[n] < 1.5), 14); print(f"L={L} integrand fit chi2/dof by number of terms:", {a: float(round(b, 2)) for a, b in c2s.items()}, "used", n)
    def KK(k, n):
        h, C, x2 = fit(n); P = np.arange(1, n+1); v = us*(1/k/us)**(P+1.)/(P+1); return 1.5*dG*np.log1p(q/k).mean()+v@h, np.sqrt(v@C@v*max(1, x2))
    def solve(k, K, sK):
        I, sI, D, gp = info[k][:4]; bs = star.get(k, 4.2); R = t+K-I
        if gp is None: return bs+R/D, np.hypot(sI, sK)/D
        h = gp[0]-bs; P = np.polyint(np.polyfit([0, .5*h, h], gp[1:], 2)); x = R/D
        for _ in range(50): x -= (np.polyval(P, x)-R)/np.polyval(np.polyder(P), x)
        return bs+x, np.hypot(sI, sK)/np.polyval(np.polyder(P), x)
    for k in ks:
        (K, s), (Kb, _) = KK(k, n), KK(k, n+1); res[L, k] = solve(k, K, np.hypot(s, K-Kb)); K1, K2, s2 = info[k][4:]; old[L, k] = solve(k, K2, np.hypot(s2, K2-K1))
        print(f"  L={L} kappa={k:<3d} K={K:.5f}({np.hypot(s, K-Kb):.5f}) beta_c={res[L,k][0]:.5f}({res[L,k][1]:.5f})   original rule 2: {old[L,k][0]:.5f}({old[L,k][1]:.5f})")
def ex(R, kk, m):
    b, s = np.array([R[k] for k in kk]).T; A = np.vander(1/np.array(kk, float), m, increasing=True)/s[:, None]; C = np.linalg.inv(A.T@A); x = C@A.T@(b/s); dof = len(kk)-m; c2 = ((A@x-b/s)**2).sum()/dof
    return x[0], C[0, 0]**.5*max(1, c2**.5), x[1]/x[0], c2
for name, R in (("AMENDED", res), ("ORIGINAL RULE 2", old)):
    kk = list(ks); done = False
    while len(kk) >= 5:
        g = lambda L, m: ex({k: R[L, k] for k in kk}, kk, m); a, b, c = g(8, 4), g(8, 3), g(6, 4); e = np.sqrt(a[1]**2+(a[0]-b[0])**2+(a[0]-c[0])**2); ok = a[3] <= 3
        print(f"{name} kappa>={kk[0]}: {a[0]:.5f} +- {e:.5f} [fit {a[1]:.5f}, order {abs(a[0]-b[0]):.5f}, L {abs(a[0]-c[0]):.5f}] c={a[2]:.3f} chi2/dof cubic {a[3]:.2f} quadratic {b[3]:.2f}", "<== RESULT BY THE RULE" if ok and not done else ""); done |= ok; kk = kk[1:]
