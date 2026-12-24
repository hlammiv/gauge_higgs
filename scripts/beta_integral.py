"""Corrected int_0^beta* a_dis dbeta for the SU(3) free-energy units (used by stage18_analyze.py).
24 Gauss nodes miss the sharp SU(3) crossover near beta = 5.6 when beta* > 6. The disordered phase is plain SU(3) at a slightly shifted coupling, so: read the shift delta(beta) at the nodes from a dense
kappa = 0 curve (su3curve/), interpolate delta (smooth), integrate the dense curve at beta + delta(beta)."""
import re, glob, functools, numpy as np
from scipy.interpolate import PchipInterpolator as P
@functools.lru_cache(None)
def curve(L):
    p = [(0., 6., 0.)]
    for f in glob.glob(f"su3curve/c_L{L}_b*.out"):
        r = open(f).read().split("\n")
        if len(r) > 2: r = r[1].split(); p.append((float(r[5]), 6*(1-float(r[8])), 6*float(r[9])))
    G = []   # from beta = 8 up: runs started from a random gauge transform of U = 1 (8^4); hot starts get trapped flux above beta ~ 18
    for f in glob.glob("su3curve/g_L8_b*.out"):
        r = open(f).read().split("\n")
        if len(r) > 2: r = r[1].split(); G.append((float(r[5]), 6*(1-float(r[8])), 6*float(r[9])))
    if G: p = [q for q in p if q[0] < 7.99]+G
    p = np.array(sorted(p)); return P(p[:, 0], p[:, 1]), P(p[::-1, 1], p[::-1, 0]), p
def correction(s, L, new=None):   # new = {beta: a} replaces nodes; s = text of a ti_betac output; returns (corrected minus Gauss integral, error estimate)
    a = np.array(re.search(r"a_dis \[(.*?)\]", s, re.S)[1].split(), float); b = float(re.search(r"betastar=([\d.]+)", s)[1]); x, w = np.polynomial.legendre.leggauss(len(a)); X, W = b*(x+1)/2, w*b/2
    a0 = a.copy()
    for v, y in (new or {}).items():
        i = np.abs(X-v).argmin(); a[i] = y if abs(X[i]-v) < 1e-5*max(1, v) else a[i]
    ref, inv, p = curve(L); d = inv(a)-X; g = np.linspace(0, b, 200001); h = g[1]
    def I(D): v = ref(np.clip(g+D, 0, p[-1, 0])); return h*(v.sum()-.5*(v[0]+v[-1]))
    c = P(np.r_[0, X, b], np.r_[0, d, d[-1]]); full = I(c(g)); half = I(P(np.r_[0, X[::2], b], np.r_[0, d[::2], d[-1]])(g)); return full-W@a0, abs(full-half)/2, d
