#!/usr/bin/env python3
"""Freezing line of the leading-order (LO) action against the full Higgs theory, all seven groups. LO interpolated in 1/kappa at the kappa of the full theory. Then: kappa where the full line passes the scaling onset, and what is missing there."""
import re, csv, sys, numpy as np
exec(open("scripts/heff_figure_all.py").read().split("S = {}")[0])
c1 = {"2T": .411, "2O": .412, "2I": .374, "S108": 1.596, "S216": 1.110, "S648": .959, "S1080": .837}   # docs/effective_H_action.md
for g in NAME:
    N, H, c0, g0 = h.par(g); F = freeze(g); d = {}
    for z in csv.DictReader(open("results/betac_all.csv")):
        if z["group"] == CSV.get(g, g): d.setdefault(float(z["kappa"]), []).append(float(z["beta_c"]))
    P = np.array(sorted((k, np.mean(v)) for k, v in d.items())); b0 = 2.2 if N == 2 else 5.7
    lo = lambda k: np.interp(1/k, np.r_[0, 1/F[::-1, 0]], np.r_[BH[g], F[::-1, 1]])
    print(f"{NAME[g]}  c0 = {c0:.4f}, LO points down to kappa {F[0,0]:g}\n   kappa   full     LO    LO/full-1   (full-LO)/beta_H*kappa^2")
    R = [(k, b, lo(k)) for k, b in P if k >= F[0, 0]]
    for k, b, l0 in R: print(f"  {k:6.2f} {b:7.3f} {l0:7.3f}  {100*(l0/b-1):+6.1f} %   {(b-l0)/BH[g]*k*k:6.2f}")
    for tol in (.01, .03, .1):
        q = [k for k, b, x in R if abs(x/b-1) > tol]; print(f"   within {100*tol:.0f} % for kappa above {max(q):g}" if q else f"   within {100*tol:.0f} % everywhere measured", end=";")
    i = P[P[:, 1] > b0]; print(f"\n   full line above beta {b0} for measured kappa <= {i[:, 0].max():g} (c0/kappa {c0/i[:, 0].max():.2f}, c1/kappa {c1[g]/i[:, 0].max():.2f})" if len(i) else "\n   full line never above the onset")
