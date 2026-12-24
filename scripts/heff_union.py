#!/usr/bin/env python3
"""Final lines from the disordered phase into a crystal, with crystals of subgroups included (perfect-crystal energies for those; own crystals with fluctuations if stage25/cryb has them). heff_union.py <group> ..."""
import sys; sys.path.insert(0, "scripts"); import heff_lines as l, heff_cry as c, heff_dis as h, numpy as np, re, glob
SUB = {"2T": ["2T"], "2O": ["2O", "2T"], "2I": ["2I", "2T"], "S108": ["S108"], "S216": ["S216", "S108"], "S648": ["S648", "S216", "S108"], "S1080": ["S1080", "S108"]}
def env(g): P = [(a, x, s) for s in SUB[g] for a, x, _ in c.ends(s) if a > .1]; return sorted({min(P, key=lambda p: r*p[0]-p[1]) for r in np.linspace(-1, 8, 901)})
def rc(g): return max(x/a for a, x, _ in env(g))
def line(g, L=6):
    N, H, c0, g0 = h.par(g); E = env(g); R = []; ks = sorted({re.search(r"_k([\d.]+)_b", f)[1] for f in glob.glob(f"stage25/dis/d_{g}_L{L}_*.done")}, key=float)
    for k in ks:
        K = float(k); P, Fd = l.Fdis(g, k, L)
        if len(P) < 30: continue
        B = np.linspace(P[3, 0], P[-1, 0], 4000); F = [3*np.log(H)+B*(1-c0/K)*a-g0*B*B/K*x for a, x, _ in E]; m = np.min(F, 0); w = np.argmin(F, 0); d = Fd(B)-m; j = np.flatnonzero((d[:-1] < 0) & (d[1:] >= 0))
        if len(j): b = B[j[0]]; R.append((K, b, E[w[j[0]]], np.interp(b, P[:, 0], P[:, 2]), np.interp(b, P[:, 0], P[:, 3])))
    return R
if __name__ == "__main__":
    for g in sys.argv[1:]:
        N, H, c0, g0 = h.par(g); print(f"{g}: crystal/frozen beta = {1/g0/rc(g):.3f} (kappa - {c0:.4f}), r* = {rc(g):.3f}")
        for K, b, e, a, x in line(g): print(f"  kappa {K} beta {b:.3f} -> ({e[0]:.2f}, {e[1]:.2f}) {e[2]} | hot start a {a:.2f} x {x:.2f}")
        for K, b, e, a, x in line(g, 8): print(f"  8^4 kappa {K} beta {b:.3f}")
