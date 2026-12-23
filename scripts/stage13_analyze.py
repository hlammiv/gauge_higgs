#!/usr/bin/env python3
"""Sigma(1080) line at kappa = 2-4.5 (docs/stage13_rules.md). Gaps from stage13g/ if present."""
import re, glob, numpy as np
t = 3*np.log(1080); dG, N, C2 = 8, 3, 18; res = {}
def parse(f, b0):
    s = open(f).read(); k = float(re.search(r"_k([\d.]+)\.out", f)[1]); L = int(re.search(r"_L(\d)", f)[1]); r = re.search(r"Gaussian \[(.*?)\] \+- \[(.*?)\]", s, re.S); G = gau(L, b0); u = np.linspace(.3, 1, 8)/k; g = np.array([1.5*dG*(G/(1+G*v)).mean() for v in u])
    m = re.search(r"I=([\d.]+)\(([\d.]+)\).*DeltaE=([\d.]+)", s); return L, k, u, (np.array(r[1].split(), float)-1)*g, np.hypot(np.array(r[2].split(), float), 0 if "7b" in f or "13" in f else 3e-4)*g, [float(x) for x in m.groups()], float((re.search(r"betastar=([\d.]+)", s) or [0, 0])[1])
def gau(L, b0): c = 2*np.sin(np.pi*np.arange(L)/L); return ((c[:, None, None, None]**2+c[None, :, None, None]**2+c[None, None, :, None]**2+c[None, None, None, :]**2).ravel())*b0*dG/(4*N*C2)
for L in (6, 8):
    for b0, ks in ((9, ("4.5", "4", "3.5")), (22, ("3", "2.5")), (60, ("2",))):
        F = [f"stage13/s13_L{L}_k{k}.out" for k in ks]; F = [f for f in F if glob.glob(f)]
        if not F: continue
        own = [parse(f, b0) for f in F]; al = own+([parse(f, 9) for f in glob.glob(f"stage7/s7_L{L}_k*.out")+glob.glob(f"stage7b/s7b_L{L}_k*.out")] if b0 == 9 else [])
        for f in glob.glob(f"stage13g/n_L{L}_b{b0}.txt"): al.append((L, 0, *[np.array(x) for x in np.loadtxt(f).T], None, 0))
        U, Y, S = [np.concatenate([a[i] for a in al]) for i in (2, 3, 4)]; us = U.max(); q = gau(L, b0)
        def fit(n): P = np.arange(1, n+1); A = (U[:, None]/us)**P/S[:, None]; C = np.linalg.pinv(A.T@A, rcond=1e-15); h = C@A.T@(Y/S); return h, C, ((A@h-Y/S)**2).sum()/(len(U)-n)
        mx = min(14, len(U)-2); x2 = [fit(n)[2] for n in range(1, mx+1)]; n = next((i+1 for i, v in enumerate(x2) if v < 1.5), mx-1); print(f"L={L} beta0={b0}: {len(U)} values, chi2/dof", " ".join(f"{v:.3g}" for v in x2), "used", n)
        def KK(k, n): h, C, z = fit(n); P = np.arange(1, n+1); v = us*(1/k/us)**(P+1.)/(P+1); return 1.5*dG*np.log1p(q/k).mean()+v@h, np.sqrt(v@C@v*max(1, z))
        for (_, k, _, _, _, (I, sI, D), bs) in own:
            (K, s), (Kb, _) = KK(k, n), KK(k, n+1)
            if b0 != 9 and len(U) > 20:   # the integrand bends too sharply at small kappa' for one polynomial (chi2/dof > 10): integrate a spline through the 24 dense nodes; error = spline of every second node, and statistics
                from scipy.interpolate import CubicSpline
                X = np.loadtxt(f"stage13g/n_L{L}_b{b0}.txt"); X = np.vstack([[0, 0, 1e-9], X]); sp = lambda Z: CubicSpline(Z[:, 0], Z[:, 1]).integrate(0, 1/k); g0 = 1.5*dG*np.log1p(q/k).mean(); K, Kb = g0+sp(X), g0+sp(np.vstack([X[::2], X[-1:]]) if len(X) % 2 == 0 else X[::2]); rg = np.random.default_rng(1)
                s = np.std([sp(np.c_[X[:, 0], X[:, 1]+X[:, 2]*rg.normal(size=len(X))]) for _ in range(200)])
            R = t+K-I; eF = np.sqrt(sI**2+s**2+(K-Kb)**2); G = {}
            for f in glob.glob(f"stage13g/g_L{L}_k{k:g}_b*_*.out"):
                w = open(f).read().strip().split("\n")[-1].split(); b = float(re.search(r"_b([\d.]+)_", f)[1]); G.setdefault(b, {})[f.split("_")[-1][:-4]] = (6*(1-float(w[8])), 6*float(w[9]), float(w[13]))
            G = {b: v for b, v in G.items() if len(v) == 2}
            if len(G) >= 2:
                b = np.array(sorted(G)); g = np.array([G[x]["hot"][0]-G[x]["cold"][0] for x in b]); W = np.array([G[x]["cold"][2]-G[x]["hot"][2] for x in b]); p = np.polyfit(b-bs, g, min(2, len(b)-1)); ip = np.polyint(p); xs = np.linspace(-.5*bs, bs, 200001); x = xs[np.abs(np.polyval(ip, xs)-R-1e9*((np.polyval(p, xs) <= 0))).argmin()]; gap = np.polyval(p, x); dW = np.interp(bs+x, b, W)
                note = f"gaps {dict(zip(b.tolist(), g.round(3).tolist()))}"
            else: x, gap, dW, note = R/D, D, np.nan, "needs gap" if abs(R/D) > .02*bs else ""
            res[L, k] = (bs+x, eF/gap); print(f"  kappa={k:g} K={K:.4f}({s:.4f},{abs(K-Kb):.4f}) I={I:.4f} R={R:+.4f} beta_c={bs+x:.3f}({eF/gap:.3f})  same as dkappa={eF/(8*dW):.4f}  {note}")
