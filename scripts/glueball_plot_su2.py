#!/usr/bin/env python3
"""Glueball masses of 2T, 2O, 2I against a^2 sigma, one-state fits to C(2)..C(6), linear extrapolation per group and with one common continuum value -> glueball_SU2.png. Small grey: C(1)/C(2) (excited states). SU(2): hep-lat/0404008."""
import sys, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, "scripts"); from glueball_meff_su2 import run, R2; from concurrent.futures import ProcessPoolExecutor
def fit(A, y, e): V = np.linalg.inv(A.T@(A/e[:, None]**2)); b = V@(A.T@(y/e**2)); return b, V, (((y-A@b)/e)**2).sum()
if __name__ == "__main__":
    gs = ("2T", "2O", "2I"); Ls = (12, 14, 18); CON = ((3.78, .07), (5.45, .11))
    with ProcessPoolExecutor(5) as ex: D = dict(ex.map(run, [(g, L) for L in Ls[::-1] for g in gs]))
    INK, MUT, C, O = "#191919", "#666666", "#257de0", "#c2560c"; X = np.linspace(0, .1, 100); plt.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": INK, "xtick.color": MUT, "ytick.color": MUT, "axes.edgecolor": "#bbbbbb"})
    fig, ax = plt.subplots(2, 3, figsize=(13, 8.4), sharex=True, sharey="row")
    for k in (0, 1):
        al = []
        for i, g in enumerate(gs):
            a = ax[k, i]; q = [D[g, L] for L in Ls]; x = np.array([o["sg"]**2 for o in q]); y, e = np.array([o[k][2:4] for o in q]).T; y1, e1 = np.array([(o[k][0][1], o[k][1][1]) for o in q]).T; al += [(x[j], y[j], e[j], i == 0, y1[j], e1[j]) for j in range(3)]
            b, V, c2 = fit(np.c_[np.ones(3), x], y, e); f = np.c_[np.ones(100), X]; s = np.sqrt(np.einsum("ij,jk,ik->i", f, V, f)); s0 = V[0, 0]**.5; print(("0++", "2++")[k], g, y.round(2), e.round(2), "continuum %.2f(%.2f) chi2 %.1f/1" % (b[0], s0, c2))
            a.axhspan(CON[k][0]-CON[k][1], CON[k][0]+CON[k][1], color="#9a9a9a", alpha=.28, lw=0, label="SU(2) continuum"); a.fill_between(X, f@b-s, f@b+s, color=C, alpha=.13, lw=0); a.plot(X, f@b, color=C, lw=2, label="fit, linear in a²σ")
            a.errorbar(R2[1:, 0]**2, R2[1:, 1+2*k]/R2[1:, 0], R2[1:, 2+2*k]/R2[1:, 0], fmt="s", ms=5, color="#8a8a8a", elinewidth=1.2, zorder=3, label="SU(2), Wilson action"); a.errorbar(x+.0016, y1, e1, fmt="^", ms=6, mfc="white", color=O, elinewidth=1.2, zorder=4, label="from C(1)/C(2), excited states (not in the fit)")
            a.errorbar(x, y, e, fmt="o", ms=9, color=C, mec="white", mew=1.2, elinewidth=1.8, zorder=5, label="fit to C(2) … C(6)"); a.errorbar([0], [b[0]], [s0], fmt="D", ms=9, color=C, mec="white", mew=1.2, elinewidth=1.8, zorder=6, label="continuum value")
            a.text(.97, .95, "continuum %s" % ("%.2f(%.0f)" % (b[0], 100*s0) if s0 < 1 else "%.1f(%.1f)" % (b[0], s0)), transform=a.transAxes, ha="right", va="top", fontsize=11.5); a.set_xlim(-.004, .1); a.set_ylim(*((2.5, 5.2), (3, 8.5))[k]); a.grid(color="#eeeeee", lw=.8); a.set_axisbelow(True); [a.spines[z].set_visible(False) for z in ("top", "right")]
            if k: a.set_xlabel("a²σ (continuum at 0)")
            else: a.set_title(g+(" (10 runs per spacing)" if g == "2T" else " (31–40 runs per spacing)"), loc="left", fontsize=13, pad=30); t = a.twiny(); t.set_xlim(a.get_xlim()); v = [0, .1, .15, .2, .25, .3]; t.set_xticks([z*z for z in v], [f"{z:g}" for z in v]); t.tick_params(length=3, labelsize=9.5); [t.spines[z].set_visible(False) for z in ("top", "right", "left", "bottom")]
        x, y, e, m, y1, e1 = np.array(al, float).T; m = m > 0; A = np.c_[np.ones(9), x*m, x*~m]
        for nm, Y, E in (("t >= 2", y, e), ("C(1)/C(2)", y1, e1)): b, V, c2 = fit(A, Y, E); print("   all three groups, common continuum,", nm, "%.2f(%.2f) chi2 %.1f/6" % (b[0], V[0, 0]**.5, c2))
        ax[k, 0].set_ylabel(("0⁺⁺", "2⁺⁺")[k]+" mass / √σ", fontsize=12)
    fig.text(.008, .925, "a√σ →", color=MUT, fontsize=10); h, l = ax[0, 0].get_legend_handles_labels(); fig.legend(h, l, loc="lower center", ncol=3, frameon=False); fig.subplots_adjust(.06, .155, .985, .905, .07, .1); fig.savefig("glueball_SU2.png", dpi=130)
