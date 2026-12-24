#!/usr/bin/env python3
"""Free energy of the disordered phase (hot starts, integral over beta from 0) against the flux crystal and the frozen phase of S_eff, Sigma(1080), small kappa.
F_crystal = 3 ln|H| + b1 a0 - b2 x0: a crystal without fluctuations (upper limit of its F); (a0, x0) of the best saved crystals. heff_crystal.py <L> [a0,x0 ...]"""
import sys, glob, re, numpy as np
from scipy.interpolate import PchipInterpolator, CubicSpline
from scipy.optimize import brentq
L = sys.argv[1]; C = [tuple(map(float, s.split(","))) for s in sys.argv[2:]] or [(2.764, 8.70), (3.00, 8.70)]; D = 3*np.log(1080); c0 = .592593
def rows(f): return [float(v) for v in next(l for l in open(f) if l[0] not in "#TSPFL").split()]
def Fcr(k, b): return D+min(b*(1-c0/k)*a-b*b/9/k*x for a, x in C)
for k in ("0.8", "1", "1.25", "1.5", "2", "2.5"):
    P = []
    for f in glob.glob(f"stage25/dis/d_L{L}_k{k}_b*.out"):
        t = [float(l.split()[3]) for l in open(f) if l.startswith("TS")]; r = rows(f); P.append((float(re.search(r"_b([\d.]+)\.out", f)[1]), r[5], r[0], r[3], np.mean(t[-3:])-np.mean(t[:3])))
    P = np.array(sorted(P)); q = CubicSpline(P[:, 0], P[:, 1]).antiderivative(); d = lambda b: q(b)-q(0)-Fcr(float(k), b); g = np.linspace(1, 8, 701); s = [d(b) for b in g]
    i = next((i for i in range(700) if s[i] < 0 <= s[i+1]), None); b0 = brentq(d, g[i], g[i+1]) if i is not None else None
    print(f"kappa {k}: disordered -> crystal at beta", f"{b0:.3f}" if b0 else "-", "| F_dis at crossing %.2f" % (q(b0)-q(0)) if b0 else "", "| b x drift:", " ".join(f"{p[0]:g}:{p[3]:.2f}{p[4]:+.2f}" for p in P if p[0] >= 4.5))
