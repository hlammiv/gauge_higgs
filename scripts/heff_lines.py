#!/usr/bin/env python3
"""All boundaries at small kappa from free energies with fluctuations: disordered (heff_dis.py, 6^4), crystals (heff_cry.py, 4^4), frozen where given. heff_lines.py <group> -> per kappa: beta(dis = crystal), which crystal."""
import sys, re, numpy as np; sys.path.insert(0, "scripts")
import heff_dis as h, heff_cry as c
from scipy.interpolate import CubicSpline, PchipInterpolator
import glob
def runs(pat):
    P = []
    for f in glob.glob(pat):
        t = open(f).read().split("\n"); r = [l for l in t if re.match(r"-?\d", l)]
        if r: v = [float(x) for x in r[0].split()]; s = [float(l.split()[3]) for l in t if l.startswith("TS")]; P.append((float(re.search(r"_b([\d.]+)\.out", f)[1]), v[5], v[0], v[3], s[-1]-s[0]))
    return np.array(sorted(P))
def Fdis(g, k, L=6): P = runs(f"stage25/dis/d_{g}_L{L}_k{k}_b*.out"); q = CubicSpline(P[:, 0], P[:, 1]).antiderivative(); return P, lambda b: q(b)-q(0)
def Fcry(g, k, i, a0, x0):
    N, H, c0, g0 = h.par(g); K = float(k); P = runs(f"stage25/cryb/c_{g}_c{i}_k{k}_b*.out"); E = lambda b: b*(1-c0/K)*a0-g0*b*b/K*x0
    if len(P) < 15: return None
    d = P[:, 1]-((1-c0/K)*a0-2*P[:, 0]*g0/K*x0); a, x, b = P[-1, 2], P[-1, 3], P[-1, 0]; q = PchipInterpolator(P[:, 0], d).antiderivative()
    return P, lambda y: 3*np.log(H)+E(y)+((b*(1-c0/K)*(a-a0)-g0*b*b/K*(x-x0)))-(q(b)-q(y)), abs(d[-1])
def table(g):
    C = [l.split() for l in open(f"stage25/cryb/cand_{g}.txt")]; ks = sorted({re.search(r"_k([\d.]+)_b", f)[1] for f in glob.glob(f"stage25/cryb/c_{g}_c0_*.done")}, key=float); R = []
    for k in ks:
        P, Fd = Fdis(g, k); o = []
        for i, a, x, f in C:
            r = Fcry(g, k, i, float(a), float(x))
            if r is None or float(a) < .7: continue
            Q, Fc, res = r; B = np.linspace(Q[0, 0], Q[-1, 0], 3000); d = Fd(B)-Fc(B); j = np.flatnonzero((d[:-1] < 0) & (d[1:] >= 0)); b0 = B[j[0]] if len(j) else np.nan
            o.append((b0, int(i), res, np.interp(b0, Q[:, 0], Q[:, 2]) if len(j) else np.nan, np.interp(b0, Q[:, 0], Q[:, 3]) if len(j) else np.nan, np.interp(b0, P[:, 0], P[:, 2]) if len(j) else np.nan, np.interp(b0, P[:, 0], P[:, 3]) if len(j) else np.nan))
        o = [q for q in o if np.isfinite(q[0])]; m = min(o) if o else None; R.append((float(k), m, o))
    return R
if __name__ == "__main__":
    for g in sys.argv[1:]:
        for k, m, o in table(g): print(g, f"kappa {k}:", "none" if m is None else f"dis -> crystal {m[1]} at beta {m[0]:.3f}  (a, x: dis {m[5]:.2f} {m[6]:.2f} -> cry {m[3]:.2f} {m[4]:.2f})  all: "+" ".join(f"c{q[1]}:{q[0]:.3f}[{q[2]:.2f}]" for q in o))
