#!/usr/bin/env python3
"""Disordered -> crystal line and crystal/frozen line of S_eff. heff_phase.py <group> <L>.
F_dis = int_0^beta dS/dbeta (heff_dis.py runs). F_crystal = 3 ln|H| + b1 a - b2 x with the perfect crystals below (no fluctuations: upper limit of F). F_frozen ~ 3 ln|H| (same approximation).
Points where x still drifts are marked *: beyond them the hot start is not the disordered phase."""
import sys, glob, re, numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
sys.path.insert(0, "scripts"); import heff_dis as h
CR = {"2T": [(6, 20), (4, 18), (2, 12)], "S1080": [(2.76393, 8.98)]}   # a, x of the perfect crystals (heff_ground.py)
def crystal(g, k, b): N, H, c0, g0 = h.par(g); return 3*np.log(H)+min((b*(1-c0/k)*a-g0*b*b/k*x, i) for i, (a, x) in enumerate(CR[g]))[0]
def dis(g, L, k):
    P = []
    for f in glob.glob(f"stage25/dis/d_{g}_L{L}_k{k}_b*.out"):
        t = open(f).read().split("\n"); r = [l for l in t if re.match(r"-?\d", l)]
        if r: v = [float(x) for x in r[0].split()]; s = [float(l.split()[3]) for l in t if l.startswith("TS")]; P.append((float(re.search(r"_b([\d.]+)\.out", f)[1]), v[5], v[6], v[0], v[3], np.mean(s[-3:])-np.mean(s[:3])))
    return np.array(sorted(P))
if __name__ == "__main__":
    g, L = sys.argv[1:3]; N, H, c0, g0 = h.par(g)
    for k in h.kaps(g):
        P = dis(g, L, k)
        if len(P) < 30: print("kappa", k, "runs:", len(P)); continue
        q = CubicSpline(P[:, 0], P[:, 1]).antiderivative(); B = np.linspace(P[1, 0], P[-1, 0], 2000); kf = float(k)
        Fd = q(B)-q(0); dc = Fd-np.array([crystal(g, kf, b) for b in B]); df = Fd-3*np.log(H); f = lambda d: next((B[i]-d[i]*(B[i+1]-B[i])/(d[i+1]-d[i]) for i in range(len(B)-1) if d[i] < 0 <= d[i+1]), np.nan)
        bad = next((p[0] for p in P if abs(p[5]) > .15), np.nan); r = lambda b: (kf-c0)/(g0*b)
        print(f"kappa {k}: dis->crystal beta {f(dc):.3f} (r = {r(f(dc)):.2f}, b2 = {g0*f(dc)**2/kf:.2f}) | dis->frozen beta {f(df):.3f} | first drifting point {bad:g} | crystal/frozen beta {(kf-c0)/g0/max(x/a for a, x in CR[g]):.3f}")
