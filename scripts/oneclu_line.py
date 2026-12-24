#!/usr/bin/env python3
"""Freezing line of the one-link cluster action by free energies. oneclu_line.py jobs <L> | ana <L> [more L]
F_dis(b) = int_0^b dF/dbeta (hot); F_froz(b) = 3 ln|H| + F1[h = 1](b*) - int_b^b* dF/dbeta (cold), F1[h = 1] from cell_free (CF_ONE), b* = 1.5 x the line of the full theory, where the frozen state hardly fluctuates."""
import sys, glob, re, numpy as np; sys.path.insert(0, "scripts"); from oneclu_scan import KS, fc, r
from scipy.interpolate import PchipInterpolator
H = {"S108": 108, "S216": 216, "S648": 648, "S1080": 1080}
def rows(g, L, k, s):
    d = []
    for f in glob.glob(f"stage28/f_{g}_L{L}_k{k:g}_b*_{s}.out"):
        l = [x for x in open(f) if x[0].isdigit()]
        if l: t = [float(y) for y in l[0].split()]; d.append((float(re.search(r"_b([\d.]+)_", f)[1]), t[0], t[3], t[4]))
    return np.array(sorted(d))
if __name__ == "__main__":
    if sys.argv[1] == "jobs":
        L = int(sys.argv[2])
        for g in KS:
            for k in KS[g]:
                b0 = fc(g, k); R = r(g, k); print(f"c_{g}_k{k:g}|1|CF_ONE={R} build/cell_free_one {g} 4 cold {k:g} {1.5*b0:.4f} 300 9 8")
                for b in b0*np.r_[.002, np.linspace(.05, 1.1, 22)]: print(f"f_{g}_L{L}_k{k:g}_b{b:.4f}_hot|1|build/oneclu {g} {L} {k:g} {R} {b:.4f} hot 100 250 11")
                for b in b0*np.r_[np.linspace(.85, 1.15, 7), 1.22, 1.3, 1.4, 1.5]: print(f"f_{g}_L{L}_k{k:g}_b{b:.4f}_cold|1|build/oneclu {g} {L} {k:g} {R} {b:.4f} cold 100 250 12")
    else:
        for g in KS:
            for k in KS[g]:
                for L in map(int, sys.argv[2:]):
                    try: Fs = float([l for l in open(f"stage28/c_{g}_k{k:g}.out") if l.startswith("F ")][0].split()[9])
                    except (OSError, IndexError): continue
                    h, c = rows(g, L, k, "hot"), rows(g, L, k, "cold")
                    if len(h) < 23 or len(c) < 11: continue
                    b0 = fc(g, k); j = next((i for i in range(1, len(h)) if h[i-1, 1]-h[i, 1] > .8), len(h)); hh = np.vstack([[0, h[0, 1], h[0, 2], 0], h[:j]]); bmax = hh[-1, 0]   # drop hot runs that froze
                    fd = PchipInterpolator(hh[:, 0], hh[:, 2]).antiderivative(); ff = PchipInterpolator(c[:, 0], c[:, 2]).antiderivative(); bs = c[-1, 0]; B = np.linspace(c[0, 0], bmax, 4000); D = fd(B)-(3*np.log(H[g])+Fs-(ff(bs)-ff(B))); i = np.flatnonzero((D[:-1] < 0) & (D[1:] >= 0))
                    err = 5*np.sqrt((hh[:, 3]**2*(b0*.05)**2).sum()+(c[:, 3]**2*(b0*.05)**2).sum())/5; print(f"{g} kappa {k:g} L={L}: a_cold(b*) {c[-1, 1]:.4f}", f"beta_c {B[i[0]]:.3f}({err/max(.3, abs(np.gradient(D, B)[i[0]])):.3f})  full {b0:.3f}  ({100*(B[i[0]]/b0-1):+.1f}%) jump in a {np.interp(B[i[0]], hh[:, 0], hh[:, 1])-np.interp(B[i[0]], c[:, 0], c[:, 1]):.2f}" if len(i) else f"no crossing in {B[0]:.2f}..{bmax:.2f}; D ends {D[0]:.3f} {D[-1]:.3f}; full {b0:.3f}")
