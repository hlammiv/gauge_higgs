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
    p = np.array(sorted(p)); return P(p[:, 0], p[:, 1]), P(p[::-1, 1], p[::-1, 0]), p
def correction(s, L):   # s = text of a ti_betac output; returns (corrected minus Gauss integral, error estimate)
    a = np.array(re.search(r"a_dis \[(.*?)\]", s, re.S)[1].split(), float); b = float(re.search(r"betastar=([\d.]+)", s)[1]); x, w = np.polynomial.legendre.leggauss(len(a)); X, W = b*(x+1)/2, w*b/2
    ref, inv, p = curve(L); d = inv(a)-X; g = np.linspace(0, b, 200001); h = g[1]
    def I(D): v = ref(np.clip(g+D, 0, p[-1, 0])); return h*(v.sum()-.5*(v[0]+v[-1]))
    c = P(np.r_[0, X, b], np.r_[0, d, d[-1]]); full = I(c(g)); half = I(P(np.r_[0, X[::2], b], np.r_[0, d[::2], d[-1]])(g)); return full-W@a, abs(full-half)/2, d
