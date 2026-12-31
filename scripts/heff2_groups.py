#!/usr/bin/env python3
"""Relaxed second order, S108 / S216: free energy per site of the disordered phase (f4_*_hot), the frozen vacuum (f4_*_cold) and the best cooled ordered state (c4_*; F = S(lam 8) - ln|H|, its fluctuations left out, which can only lower it)."""
import glob, re, numpy as np
x, w = np.polynomial.legendre.leggauss(10); x, w = (x+1)/2, w/2; C = (1, 1.2, 1.5, 2, 3)
A = lambda f: [float(z) for z in re.findall(r"^ACTION \S+ (\S+)", open(f).read(), re.M)]
for g in ("S108", "S216", "S648"):
    ln = np.log(int(g[1:])); K = {}
    for f in glob.glob(f"stage47/*4_{g}_o3_*.out"): m = re.search(r"_k([\d.]+)_b([\d.]+)_", f); K[float(m[1]), float(m[2])] = (m[1], m[2])
    for (k, b), (ks, bs) in sorted(K.items()):
        P = f"stage47/f4_{g}_o3_k{ks}_b{bs}_"; o = [f"{g} kappa {k:g} beta {b:g}:"]
        try: Fd = -4*ln+sum(q*A(P+f"hot_{l:.4f}.out")[0] for q, l in zip(w, x)); c = np.array([A(P+f"cold_{l:.4f}.out")[0] for l in C]); Fv = c[-1]-ln-np.trapezoid(c-c[-1], C); o.append(f"F dis {Fd:.2f} vacuum {Fv:.2f}")
        except Exception: pass
        s = [a[-1] for a in map(A, glob.glob(f"stage47/c4_{g}_o3_k{ks}_b{bs}_r*.out")) if len(a) == 8]
        if s: o.append(f"cooled {min(s)-ln:.2f}")
        print(" ".join(o))
