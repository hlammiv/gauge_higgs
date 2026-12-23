#!/usr/bin/env python3
"""Global-fit analysis of ti_betac scans (docs/stage10_rules.md, stage12_2O_plan.md). global_analyze.py <2T|2O|S108|S216|S648> <dir> <prefix> <beta0>
High kappa (>= 8): K from one fit per lattice of integrand values with 1/kappa' <= 1/8. Low kappa: K from all values. Then quartic in 1/kappa on 8^4."""
import re, os, glob, sys, numpy as np
g, d, pre, b0 = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]); H, C2 = {"2T": (24, 12), "2O": (48, 20), "S108": (108, 8), "S180": (180, 15), "S504": (504, 18), "S216": (216, 12), "S648": (648, 15), "S1080": (1080, 18)}[g]; N, dG = (3, 8) if g[0] == "S" else (2, 3); t = 3*np.log(H); res = {}
for L in (6, 8):
    c = 2*np.sin(np.pi*np.arange(L)/L); k2 = (c[:, None, None, None]**2+c[None, :, None, None]**2+c[None, None, :, None]**2+c[None, None, None, :]**2).ravel(); q = k2*b0*dG/(4*N*C2) if g != "S180" else np.concatenate([k2*b0/(4*N*c) for c in [.9]*5+[3.5]*3]); R = {}; Z = []
    for f in glob.glob(f"{d}/{pre}_L{L}_k*.out"):
        if not os.path.exists(f[:-4]+".done"): continue
        s = open(f).read(); k = float(re.search(r"_k([\d.]+)\.out", f)[1]); m = re.search(r"I=([\d.]+)\(([\d.]+)\).*DeltaE=([\d.]+)", s); r = re.search(r"Gaussian \[(.*?)\] \+- \[(.*?)\]", s, re.S)
        u = np.linspace(.3, 1, 8)/k; G = np.array([1.5*dG*(q/(1+q*v)).mean() for v in u]); Z += list(zip(u, (np.array(r[1].split(), float)-1)*G, np.array(r[2].split(), float)*G)); R[k] = (float(m[1]), float(m[2]), float(m[3]), float(re.search(r"betastar=([\d.]+)", s)[1]))
        bad = [n for n in ("a_dis", "a_ord") for a in [np.array(re.search(n+r" \[(.*?)\]", s, re.S)[1].split(), float)] if (np.diff(a) > .02).any()]
        if bad: print("   check for a phase jump:", f, bad)
    if not R: continue
    Z = np.array(sorted(Z)); print(f"L={L}: {len(R)} kappas")
    for name, cut, sel in (("high", .125+1e-9, lambda k: k >= 8), ("low", 9, lambda k: k < 8)):
        ks = sorted(k for k in R if sel(k)); 
        if not ks: continue
        U, Y, S = Z[Z[:, 0] <= cut].T; us = U.max()
        def fit(n): P = np.arange(1, n+1); A = (U[:, None]/us)**P/S[:, None]; C = np.linalg.pinv(A.T@A, rcond=1e-15); h = C@A.T@(Y/S); return h, C, ((A@h-Y/S)**2).sum()/(len(U)-n)
        x2 = [fit(n)[2] for n in range(1, 16)]; n = next((i+1 for i, v in enumerate(x2[:14]) if v < 1.5), 14); print(f" {name}: {len(U)} integrand values, chi2/dof by terms", " ".join(f"{v:.2f}" for v in x2[:9]), "used", n)
        def KK(k, n): h, C, z = fit(n); P = np.arange(1, n+1); v = us*(1/k/us)**(P+1.)/(P+1); return 1.5*dG*np.log1p(q/k).mean()+v@h, np.sqrt(v@C@v*max(1, z))
        for k in ks:
            I, sI, D, bs = R[k]; (K, s), (Kb, _) = KK(k, n), KK(k, n+1); x, sl = (t+K-I)/D, D; gf = [(float(re.search(r"_b([\d.]+)_hot", a)[1]), a) for a in glob.glob(f"{d}/gap_L{L}_k{k:g}_b*_hot.out")]
            if abs(x) > .02 and len(gf) >= 2:   # measured gap: hot minus cold energy at beta* (scan) and the extra betas
                e6 = lambda a: 6*(1-float(open(a).read().split("\n")[1].split()[8])); P = np.polyfit([0]+[v-bs for v, _ in gf], [D]+[e6(a)-e6(a.replace("hot", "cold")) for _, a in gf], min(2, len(gf))); Q = np.polyint(P)
                for _ in range(60): x -= (np.polyval(Q, x)-(t+K-I))/np.polyval(P, x)
                sl = np.polyval(P, x); gd = True
            else: gd = abs(x) <= .02
            b = bs+x; e = np.sqrt(sI**2+s**2+(K-Kb)**2)/abs(sl); res[L, k] = (b, e); print(f"  L={L} kappa={k:<5g} K={K:.5f}({s:.5f},{abs(K-Kb):.5f}) DeltaE={D:.4f} beta_c={b:.5f}({e:.5f})", "" if gd else "  needs gap correction")
def ex(kk, m): b, s = np.array([res[8, k] for k in kk]).T; A = np.vander(1/np.array(kk), m, increasing=True)/s[:, None]; C = np.linalg.inv(A.T@A); x = C@A.T@(b/s); c2 = ((A@x-b/s)**2).sum()/(len(kk)-m); return x[0], C[0, 0]**.5*max(1, c2**.5), x[1]/x[0], c2
cm = [k for (L, k) in res if L == 8 and k >= 8 and (6, k) in res]; dd = np.array([res[8, k][0]-res[6, k][0] for k in cm]); w = np.array([1/(res[8, k][1]**2+res[6, k][1]**2) for k in cm]); sh = (w*dd).sum()/w.sum(); print(f"mean 8^4-6^4 shift {sh:+.5f}({w.sum()**-.5:.5f})")
kk = sorted(k for (L, k) in res if L == 8 and k >= 8); done = False
while len(kk) >= 7:
    a, b, c = ex(kk, 5), ex(kk, 4), ex(kk, 3); e = np.sqrt(a[1]**2+(a[0]-b[0])**2+sh**2); ok = a[3] <= 3
    print(f"kappa>={kk[0]:g}: quartic {a[0]:.5f} +- {e:.5f} [fit {a[1]:.5f}, |quartic-cubic| {abs(a[0]-b[0]):.5f}, L {abs(sh):.5f}] c={a[2]:.3f}; chi2/dof quartic {a[3]:.2f} cubic {b[3]:.2f} quadratic {c[3]:.2f}; cubic {b[0]:.5f}", "<== RESULT BY THE RULE" if ok and not done else ""); done |= ok; kk = kk[1:]
