#!/usr/bin/env python3
"""Improved leading order: same action (b1, b2) but with exact single-link moments instead of 1/kappa: b1 = beta r^4, b2 = beta^2 g0/kappa * V (stage27/mom_*). No new runs: the freezing line of the LO action is a curve in the (b1, b2) plane. Compared with the full Higgs theory."""
import glob, csv, numpy as np
exec(open("scripts/heff_figure_all.py").read().split("S = {}")[0])
def mom(g):
    d = {}
    for f in glob.glob(f"stage27/mom_{g}_?.txt"):
        for l in open(f):
            if l[0] != "#": k, _, r, _, v, *_ = l.split(); d[float(k)] = (float(r), float(v))
    k = np.array(sorted(d)); return k, np.array([d[x] for x in k])
if __name__ == "__main__":
    for g in NAME:
        N, H, c0, g0 = h.par(g); F = np.vstack([freeze(g), [1e9, BH[g]]]); b1 = F[:, 1]*(1-c0/F[:, 0]); b2 = F[:, 1]**2*g0/F[:, 0]; o = np.argsort(b2); K, m = mom(g); full = {}
        for z in csv.DictReader(open("results/betac_all.csv")):
            if z["group"] == CSV.get(g, g): full.setdefault(float(z["kappa"]), []).append(float(z["beta_c"]))
        print(f"{NAME[g]}: LO line known up to b2 = {b2.max():.2f}\n   kappa   full     LO           improved      r^4    V")
        for k in sorted(full):
            if k > 21 or k < K[0]: continue
            f = np.mean(full[k]); r, V = (np.interp(1/k, 1/K[::-1], m[::-1, i]) for i in (0, 1)); B = np.linspace(BH[g]*.9, 14, 20000); x2 = B*B*g0/k*V; d = B*r-np.interp(x2, b2[o], b1[o]); i = np.flatnonzero(d > 0)
            i = i[0] if len(i) and x2[i[0]] <= b2.max()*1.0001 else None; lo = np.interp(1/k, 1/F[::-1, 0], F[::-1, 1]) if k >= F[0, 0] else None
            print(f"  {k:6.2f} {f:7.3f}", "   --          " if lo is None else f"{lo:7.3f} ({100*(lo/f-1):+5.1f}%)", " beyond range " if i is None else f"{B[i]:7.3f} ({100*(B[i]/f-1):+5.1f}%)", f" {r:.3f} {V:.3f}")
