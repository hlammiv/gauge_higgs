#!/usr/bin/env python3
"""Glueball masses of the four SU(3) subgroups against a^2 sigma, linear extrapolation per group -> glueball_SU3.png. Mass from C(1)/C(2), first 6 of 20 blocks dropped; SU(3): hep-lat/0404008.
Dashed line = only two spacings (no test of linearity). Different actions of one group are never fitted together."""
import glob, sys, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, "scripts"); import glueball as G; G.SKIP = 6
S = {"S108": ("Σ(36×3)", ["stage35/G_S108_12_*_r*.out", "stage35/G_S108_14_*_r*.out"], []),
     "S216": ("Σ(72×3), 4-term action", ["stage41/T_S216p_14_0.9864_r*.out", "stage41/T_S216p_14_1.0171_r*.out"], ["stage35/G_S216_12_*_r*.out", "stage35/G_S216_14_*_r*.out"]),
     "S648": ("Σ(216×3)", ["stage35/G_S648_12_*_r*.out", "stage35/G_S648_14_*_r*.out", "stage40/G_S648_16_1.3_r*_p1.out"], []),
     "S1080": ("Σ(360×3)", ["stage35/G_S1080_12_*_r*.out", "stage35/G_S1080_14_*_r*.out", "stage40/G_S1080_18_1.087_r*_p1.out"], [])}
CON = {"0++": (3.55, .07), "2++": (4.78, .09)}
def run(p): o = G.analyse("+".join(sorted(glob.glob(p))))[5]; return p, (o["sig"][0]**2, *[z for c in ("0++", "2++") for z in (o[c][2][1], o[c][3][1])])
if __name__ == "__main__":
    with ProcessPoolExecutor(4) as ex: D = dict(ex.map(run, [p for v in S.values() for p in v[1]+v[2]]))
    R = np.array([(.3148,.909,.015,1.52,.05),(.3133,.945,.021,1.57,.06),(.2607,.795,.013,1.279,.022),(.19466,.648,.011,.922,.013),(.1293,.448,.011,.636,.012)])   # a sqrt(sigma), a m(0++), error, a m(2++), error
    INK, MUT, C, O = "#191919", "#666666", "#257de0", "#c2560c"; X = np.linspace(0, .135, 100)
    plt.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": INK, "xtick.color": MUT, "ytick.color": MUT, "axes.edgecolor": "#bbbbbb"})
    fig, ax = plt.subplots(2, 4, figsize=(15, 8.2), sharex=True, sharey="row")
    for j, (g, (nm, P, Q)) in enumerate(S.items()):
        for i, c in enumerate(("0++", "2++")):
            a = ax[i, j]; d = np.array([D[p] for p in P]); x, y, e = d[:, 0], d[:, 1+2*i], d[:, 2+2*i]; A = np.c_[np.ones(len(x)), x]; V = np.linalg.inv(A.T@(A/e[:, None]**2)); b = V@(A.T@(y/e**2)); f = np.c_[np.ones(100), X]; s = np.sqrt(np.einsum("ij,jk,ik->i", f, V, f)); s0 = V[0, 0]**.5
            print(g, c, "a sqrt(sigma)", np.sqrt(x).round(3), y.round(2), e.round(2), "continuum %.2f(%.2f) chi2 %.1f/%d" % (b[0], s0, (((y-A@b)/e)**2).sum(), len(x)-2))
            a.axhspan(CON[c][0]-CON[c][1], CON[c][0]+CON[c][1], color="#9a9a9a", alpha=.28, lw=0, label="SU(3) continuum")
            a.fill_between(X, f@b-s, f@b+s, color=C, alpha=.13, lw=0); a.plot(X, f@b, color=C, lw=2, ls="-" if len(x) > 2 else (0, (5, 3)), label="fit, linear in a²σ (dashed: two spacings only)" if j == 2 else None)
            a.errorbar(R[:, 0]**2, R[:, 1+2*i]/R[:, 0], R[:, 2+2*i]/R[:, 0], fmt="s", ms=5, color="#8a8a8a", elinewidth=1.2, zorder=3, label="SU(3), Wilson action")
            if Q: q = np.array([D[p] for p in Q]); a.errorbar(q[:, 0], q[:, 1+2*i], q[:, 2+2*i], fmt="^", ms=8, mfc="white", color=O, elinewidth=1.4, zorder=4, label="Σ(72×3), older action (not in the fit)")
            a.errorbar(x, y, e, fmt="o", ms=9, color=C, mec="white", mew=1.2, elinewidth=1.8, zorder=5, label="discrete group"); a.errorbar([0], [b[0]], [s0], fmt="D", ms=9, color=C, mec="white", mew=1.2, elinewidth=1.8, zorder=6, label="its continuum value")
            a.text(.97, .95, "continuum %.2f(%.0f)" % (b[0], 100*s0) if s0 < 1 else "continuum %.1f(%.1f)" % (b[0], s0), transform=a.transAxes, ha="right", va="top", fontsize=11); a.grid(color="#eeeeee", lw=.8); a.set_axisbelow(True); [a.spines[k].set_visible(False) for k in ("top", "right")]
            a.set_xlim(-.006, .135); a.set_ylim(*((2, 6.5) if i == 0 else (2.5, 9)))
            if i: a.set_xlabel("a²σ")
            else:
                a.set_title(nm, loc="left", fontsize=13, pad=30); t = a.twiny(); t.set_xlim(a.get_xlim()); v = [0, .15, .2, .25, .3, .35]; t.set_xticks([k*k for k in v], [f"{k:g}" for k in v]); t.tick_params(length=3, labelsize=9); [t.spines[k].set_visible(False) for k in ("top", "right", "left", "bottom")]
        ax[0, 0].set_ylabel("0⁺⁺ mass / √σ"); ax[1, 0].set_ylabel("2⁺⁺ mass / √σ")
    fig.text(.012, .925, "a√σ →", color=MUT, fontsize=10)
    H = {}; [H.setdefault(l, h) for a in ax.flat for h, l in zip(*a.get_legend_handles_labels())]; fig.legend(H.values(), H.keys(), loc="lower center", ncol=3, frameon=False, fontsize=11); fig.subplots_adjust(.055, .165, .985, .9, .08, .12); fig.savefig("glueball_SU3.png", dpi=130)
