#!/usr/bin/env python3
"""Triple point of S_eff for Sigma(1080): F of the three phases at kappa = 3.1-4 with fluctuations. Disordered: stage23/wedge hot runs (6^4) below beta 7.4; frozen: cold runs (6^4), from bmax down; crystal: stage25/cry (4^4) from beta 10 down."""
import numpy as np, glob, re, sys
from scipy.interpolate import CubicSpline, PchipInterpolator
sys.argv = ["x", "6"]; src = open("scripts/heff_wedge2.py").read().split("FO = {k: ford(k)")[0]; exec(src)
c0, g0, a0, x0 = 16/27, 1/9, 2.763932, 8.98; res = {}
def Fcr(k):
    P = []
    for f in glob.glob("stage25/cry/c_k*_b*.out"):
        kk, b = re.search(r"c_k([\d.]+)_b([\d.]+)\.out", f).groups()
        if float(kk) == k and float(b) <= 10: v = [float(q) for q in next(l for l in open(f) if l[0].isdigit()).split()]; P.append((float(b), v[5]-((1-c0/k)*a0-2*float(b)*g0/k*x0)))
    P.sort(); p = PchipInterpolator(*zip(*P)).antiderivative(); return lambda b: D+b*(1-c0/k)*a0-g0*b*b/k*x0-(p(P[-1][0])-p(b))
C = {k: Fcr(k) for k in (2.9, 3.2, 4.0)}
def cr(k, b): ks = sorted(C); e = [C[q](b)-(D+b*(1-c0/q)*a0-g0*b*b/q*x0) for q in ks]; return D+b*(1-c0/k)*a0-g0*b*b/k*x0+np.interp(k, ks, e)
for k in ("3", "3.1", "3.2", "3.3", "3.5"):
    fo = ford(k); bb = np.array(sorted(fo)); FO = PchipInterpolator(bb, [fo[b] for b in bb]); B = [b for b in grid(K[k]) if b <= 7.4]; F = CubicSpline(B, [rd(k, b, "hot")[5] for b in B]).antiderivative(); g = np.linspace(6, 7.4, 1401); fd = F(g)-F(0); fc = np.array([cr(float(k), b) for b in g]); fr = FO(g)
    z = lambda d, u=g: ["%.2f" % u[i] for i in range(len(u)-1) if d[i]*d[i+1] < 0]; G = np.linspace(6.5, 10, 3501); print("kappa", k, "dis=crystal", z(fd-fc), "dis=frozen", z(fd-fr), "frozen=crystal", z(FO(G)-np.array([cr(float(k), b) for b in G]), G), "| at 7.2: dis %.3f fro %.3f cry %.3f" % (F(7.2)-F(0), FO(7.2), cr(float(k), 7.2)))
