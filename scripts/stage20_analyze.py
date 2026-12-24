#!/usr/bin/env python3
"""8^4 freezing points close to the beta = infinity end, beta0 = 100 (stage 20). Same method as stage18_analyze.py; the gap between the phases follows its weak-coupling law D(beta) = D(beta*) beta*/beta when beta_c is off beta*."""
import re, os, glob, sys, numpy as np
from scipy.interpolate import CubicSpline
from beta_integral import correction
L = int(os.environ.get('LL', 8)); N, dG, b0 = 3, 8, 100;   # LL=6: 6^4 repeat (stage21; disordered starts already without trapped flux)
C2 = {"S108": 8, "S216": 12, "S648": 15, "S1080": 18}; H = {"S108": 108, "S216": 216, "S648": 648, "S1080": 1080}
c = 2*np.sin(np.pi*np.arange(L)/L); k2 = (c[:, None, None, None]**2+c[None, :, None, None]**2+c[None, None, :, None]**2+c[None, None, None, :]**2).ravel()
row = lambda f: open(f).read().split("\n")[1].split()
for g in C2:
    t = 3*np.log(H[g]); q = k2*b0*dG/(4*N*C2[g]); X = []
    for f in glob.glob(f"stage20n/n_{g}_L{L}_b100_u*_ord.out"):
        u = float(re.search(r"_u([\d.]+)_", f)[1]); z = next((a for a in (f.replace("ord", "dis").replace("_L6_", "_L8_"), f"stage19n/n_{g}_L8_b22_u{u:.3f}_dis.out") if os.path.exists(a[:-4]+".done")), None)
        if z is None or not os.path.exists(f[:-4]+".done"): continue
        o, z = row(f), row(z); X.append((u, 8*(float(o[13])-float(z[13]))/u**2-1.5*dG*(q/(1+q*u)).mean(), 8*np.hypot(float(o[14]), float(z[14]))/u**2))
    if len(X) < 6: print(g, len(X), "nodes"); continue
    X = np.vstack([[0, 0, 1e-9], sorted(X)]); print(g, len(X)-1, "nodes", X[-1, 0], "; f - Gaussian:", X[::4, 1].round(2)); sp = lambda Z, k: CubicSpline(Z[:, 0], Z[:, 1]).integrate(0, 1/k); rg = np.random.default_rng(1)
    for f in sorted(glob.glob(f"stage{20 if L == 8 else 21}/{g}_L{L}_b100_k*.out")):
        s = open(f).read(); m = re.search(r"I=([\d.]+)\(([\d.]+)\).*DeltaE=([\d.]+)", s)
        if not m: continue
        k = float(re.search(r"_k([\d.]+)\.out", f)[1]); bs = float(re.search(r"betastar=([\d.]+)", s)[1]); new = {float(re.search(r"_b([\d.]+)_gauge", a)[1]): 6*(1-float(row(a)[8])) for a in glob.glob(f"stage20r/r_{g}_k{k:g}_b*_gauge.out") if L == 8 and os.path.exists(a[:-4]+".done")}
        C, eC, d = correction(s, L, new); I, sI, D = float(m[1])+C, np.hypot(float(m[2]), eC), float(m[3]); cold = f"stage20r/r_{g}_k{k:g}_b{bs:.8f}_cold.out"; dW = np.nan
        if new and min(abs(v-bs) for v in new) < 1e-6 and os.path.exists(cold): D = new[min(new, key=lambda v: abs(v-bs))]-6*(1-float(row(cold)[8])); dW = float(row(cold)[13])-float(row(cold.replace("cold", "gauge"))[13])
        nn = sum((np.abs(np.array(list(new) or [-1.])-v) < 1e-5*v).any() for v in bs*(np.polynomial.legendre.leggauss(len(d))[0]+1)/2 if v > 8), sum(v > 8 for v in bs*(np.polynomial.legendre.leggauss(len(d))[0]+1)/2); KG = 1.5*dG*np.log1p(q/k).mean(); K = KG+sp(X, k)
        st = np.std([sp(np.c_[X[:, 0], X[:, 1]+X[:, 2]*rg.normal(size=len(X))], k) for _ in range(200)]); Z = X[::2] if len(X) % 2 else np.vstack([X[::2], X[-1:]]); h = abs(sp(X, k)-sp(Z, k)); R = t+K-I; b = bs*np.exp(R/(D*bs)); e = np.sqrt(sI**2+st**2+h**2)*b/(D*bs)
        print(f"{g} kappa={k:g} K={K:.4f}({st:.4f},{h:.4f}) I={I:.4f}({sI:.4f}) [corr {C:+.4f}({eC:.4f})] beta*={bs} DeltaE={D:.4f} R={R:+.4f} redone nodes {nn[0]}/{nn[1]}, dW={dW:.3f}: beta_c={b:.3f}({e:.3f}), same as dkappa {e*D*bs/b/(8*dW):.4f}", "extrapolates nodes!" if 1/k > X[-1, 0]+1e-9 else "")
