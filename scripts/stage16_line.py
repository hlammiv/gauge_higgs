#!/usr/bin/env python3
"""2O line at kappa <= 6: K from a smoothing spline through all integrand nodes (all kappa units at beta0 = 8.8, both lattices), I and DeltaE from the unit, measured gap if stage16/gap files exist."""
import re, glob, numpy as np
from scipy.interpolate import UnivariateSpline
N, dG, C2, b0, t = 2, 3, 20, 8.8, 3*np.log(48); out = {}
for L in (6, 8):
    c = 2*np.sin(np.pi*np.arange(L)/L); k2 = sum(np.meshgrid(*[c**2]*4)).ravel(); q = k2*b0*dG/(4*N*C2); Z = []; R = {}
    for f in glob.glob(f"stage12/s12_L{L}_k*.out")+glob.glob(f"stage16/s12_L{L}_k*.out"):
        s = open(f).read(); k = float(re.search(r"_k([\d.]+)\.out", f)[1]); m = re.search(r"I=([\d.]+)\(([\d.]+)\).*DeltaE=([\d.]+)", s); r = re.search(r"Gaussian \[(.*?)\] \+- \[(.*?)\]", s, re.S)
        u = np.linspace(.3, 1, 8)/k; G = np.array([1.5*dG*(q/(1+q*v)).mean() for v in u]); Z += list(zip(u, (np.array(r[1].split(), float)-1)*G, np.array(r[2].split(), float)*G)); R[k] = [float(x) for x in m.groups()]+[float(re.search(r"betastar=([\d.]+)", s)[1])]
    Z = np.array(sorted(Z)); u, i = np.unique(Z[:, 0].round(7), return_inverse=True); w = np.bincount(i, Z[:, 2]**-2); y = np.bincount(i, Z[:, 1]*Z[:, 2]**-2)/w; w = np.sqrt(w)
    sp = [UnivariateSpline(np.r_[0, u], np.r_[0, y], np.r_[1e6, w], s=len(u)*a) for a in (1., .5, 2.)]; print(f"L={L} nodes {len(u)} chi2/n {((sp[0](u)-y)**2*w**2).mean():.2f} knots {len(sp[0].get_knots())}")
    for k in sorted(R):
        if k > 6: continue
        K = [1.5*dG*np.log1p(q/k).mean()+s.integral(0, 1/k) for s in sp]; I, sI, D, bs = R[k]; e = np.hypot(sI, max(abs(K[0]-K[1]), abs(K[0]-K[2]), 5e-4)); g = {bs: D}
        for f in glob.glob(f"stage16/gap_L{L}_k{k:g}_b*_hot.out"):
            if f.split('_')[-2] == 'b': continue
            E = [6*(1-float(open(x).read().split("\n")[1].split()[8])) for x in (f, f.replace("hot", "cold"))]; b = float(re.search(r"_b([\d.]+)_", f)[1])
            if b == bs: g[b] = E[0]-E[1]
            else: g[b] = E[0]-E[1]
        r = t+K[0]-I; b = np.array(sorted(g)); P = np.polyfit(b-bs, [g[x] for x in b], min(2, len(b)-1)); Q = np.polyint(P); x = r/D
        for _ in range(80): x -= .5*(np.polyval(Q, x)-r)/np.polyval(P, x)
        sl = np.polyval(P, x); out[L, k] = (bs+x, e/abs(sl)); print(f"  k={k:g} K={K[0]:.4f} spread {np.ptp(K):.4f} R={r:+.4f} beta*={bs} gaps {({float(a): round(float(v), 3) for a, v in g.items()})} beta_c={bs+x:.4f}({e/abs(sl):.4f})")
