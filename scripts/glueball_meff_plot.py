#!/usr/bin/env python3
"""Effective masses of the 2T glueballs (stage35/fit_2T.npy from glueball_fit.py) -> glueball_2T_meff.png; continuum values for several fit ranges."""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = np.load("stage35/fit_2T.npy", allow_pickle=True).item(); LL = (12, 14, 18); INK, MUT, C = "#191919", "#666666", "#257de0"
R2 = np.array([(.3667,1.212,.022,1.95,.09),(.2879,.994,.018,1.56,.05),(.2879,1.015,.013,1.562,.029),(.2388,.834,.013,1.340,.027),(.1768,.658,.010,.954,.013)])
for ch in ("0++", "2++"):
    for r in ((1, 2), (1, 6), (2, 3), (2, 6)):
        q = [D[f"{L}{ch}"] for L in LL]; x = np.array([z[0][0]**2 for z in q]); y, e = np.array([z[3][r][:2] for z in q]).T; A = np.c_[np.ones(3), x]; V = np.linalg.inv(A.T@(A/e[:, None]**2)); b = V@(A.T@(y/e**2)); w = 1/e**2; print(ch, "t %d-%d" % r, "continuum %.2f(%.2f)" % (b[0], V[0, 0]**.5), "chi2 %.1f/1" % (((y-A@b)/e)**2).sum(), " constant %.2f(%.2f) chi2 %.1f/2" % ((w@y)/w.sum(), w.sum()**-.5, w@(y-(w@y)/w.sum())**2))
plt.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": INK, "xtick.color": MUT, "ytick.color": MUT, "axes.edgecolor": "#bbbbbb"})
fig, ax = plt.subplots(2, 3, figsize=(12.5, 7.6), sharex=True, sharey="row")
for i, (ch, nm, yl) in enumerate((("0++", "0⁺⁺", (1, 6)), ("2++", "2⁺⁺", (2, 9)))):
    for a, L in zip(ax[i], LL):
        (sg, LT), m, e, R = D[f"{L}{ch}"]; t = np.arange(len(m)); k = np.isfinite(m) & np.isfinite(e) & (e < 3); M, dM, x2 = R[1, 6]
        o = np.argsort(R2[:, 0]); ref = np.interp(sg, R2[o, 0], (R2[:, 1+2*i]/R2[:, 0])[o]); a.axhline(ref, color="#8a8a8a", lw=1.5, ls=(0, (5, 3)), label="published SU(2), same spacing")
        a.fill_between([1, 5.4], M-dM, M+dM, color=C, alpha=.18, lw=0, label="fit to C(1)…C(6)"); a.plot([1, 5.4], [M, M], color=C, lw=2)
        a.errorbar(t[k], m[k], e[k], fmt="o", ms=8, color=C, mec="white", mew=1.2, elinewidth=1.6, zorder=5, label="2T, from C(t)/C(t+1)")
        a.text(.97, .94, f"fit {M:.2f}({100*dM:.0f}),  χ² {x2:.1f} / 4", transform=a.transAxes, ha="right", va="top", fontsize=10.5); a.set_title(f"{nm},  a√σ = {sg:.3f}", loc="left", fontsize=12); a.set_ylim(*yl); a.set_xlim(-.4, 5.5); a.set_xticks(range(6)); a.grid(color="#eeeeee", lw=.8); a.set_axisbelow(True); [a.spines[q].set_visible(False) for q in ("top", "right")]
    ax[i, 0].set_ylabel("effective mass / √σ")
for a in ax[1]: a.set_xlabel("t (time slices)")
h, l = ax[0, 0].get_legend_handles_labels(); fig.legend(h, l, loc="lower center", ncol=3, frameon=False); fig.subplots_adjust(.06, .14, .985, .95, .06, .2); fig.savefig("glueball_2T_meff.png", dpi=150)
