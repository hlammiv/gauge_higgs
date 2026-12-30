#!/usr/bin/env python3
"""Sigma(360x3) glueballs against a^2 sigma for both actions -> glueball_S1080.png. Joint fit: one common continuum value, own a^2 slope for each action (lattice artifacts differ, the continuum must not). Mass from C(1)/C(2), first 6 of 20 blocks dropped; SU(3): hep-lat/0404008."""
import glob, sys, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, "scripts"); import glueball as G; G.SKIP = 6
S = [("16-term action", "#c2560c", "^", ["stage35/G_S1080_12_*_r*.out", "stage35/G_S1080_14_*_r*.out", "stage40/G_S1080_18_1.087_r*_p1.out"]), ("4-term action", "#257de0", "o", ["stage41/T_S1080p_14_0.8753_r*.out", "stage41/T_S1080p_14_0.89_r*.out"])]
R = np.array([(.3148,.909,.015,1.52,.05),(.3133,.945,.021,1.57,.06),(.2607,.795,.013,1.279,.022),(.19466,.648,.011,.922,.013),(.1293,.448,.011,.636,.012)]); CON = ((3.55, .07), (4.78, .09))
def run(p): fs = [f for f in sorted(glob.glob(p)) if "\nGLB" in open(f).read()]; o = G.analyse("+".join(fs))[5]; return p, (o["sig"][0]**2, *[z for c in ("0++", "2++") for z in (o[c][2][1], o[c][3][1])])
def fit(A, y, e): V = np.linalg.inv(A.T@(A/e[:, None]**2)); b = V@(A.T@(y/e**2)); return b, V, (((y-A@b)/e)**2).sum()
if __name__ == "__main__":
    with ProcessPoolExecutor(4) as ex: D = dict(ex.map(run, [p for s in S for p in s[3]]))
    INK, MUT = "#191919", "#666666"; X = np.linspace(0, .11, 100); plt.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": INK, "xtick.color": MUT, "ytick.color": MUT, "axes.edgecolor": "#bbbbbb"})
    fig, ax = plt.subplots(1, 2, figsize=(12, 5.8))
    for i, a in enumerate(ax):
        d = [np.array([D[p] for p in s[3]]) for s in S]; x, y, e = (np.concatenate([q[:, k] for q in d]) for k in (0, 1+2*i, 2+2*i)); m = np.repeat([0, 1], [len(q) for q in d]); A = np.c_[np.ones(len(x)), x*(m == 0), x*(m == 1)]; b, V, c2 = fit(A, y, e); s0 = V[0, 0]**.5
        print(("0++", "2++")[i], "a sqrt(sigma)", np.sqrt(x).round(3), y.round(2), e.round(2), "joint %.2f(%.2f) chi2 %.1f/%d" % (b[0], s0, c2, len(x)-3))
        for k in (0, 1): bb, VV, cc = fit(np.c_[np.ones((m == k).sum()), x[m == k]], y[m == k], e[m == k]); print("   alone", S[k][0], "%.2f(%.2f) chi2 %.1f/%d" % (bb[0], VV[0, 0]**.5, cc, (m == k).sum()-2))
        a.axhspan(CON[i][0]-CON[i][1], CON[i][0]+CON[i][1], color="#9a9a9a", alpha=.28, lw=0, label="SU(3) continuum"); a.errorbar(R[:, 0]**2, R[:, 1+2*i]/R[:, 0], R[:, 2+2*i]/R[:, 0], fmt="s", ms=5, color="#8a8a8a", elinewidth=1.2, zorder=3, label="SU(3), Wilson action")
        for k in (0, 1):
            f = np.c_[np.ones(100), X*(k == 0), X*(k == 1)]; s = np.sqrt(np.einsum("ij,jk,ik->i", f, V, f)); nm, col, mk, _ = S[k]; a.fill_between(X, f@b-s, f@b+s, color=col, alpha=.10, lw=0); a.plot(X, f@b, color=col, lw=2, ls=("--", "-")[k]); a.errorbar(x[m == k], y[m == k], e[m == k], fmt=mk, ms=9, color=col, mec="white", mew=1.2, elinewidth=1.8, zorder=5, label="Σ(360×3), "+nm)
        a.errorbar([0], [b[0]], [s0], fmt="D", ms=9, color=INK, mec="white", mew=1.2, elinewidth=1.8, zorder=6, label="common continuum value"); a.text(.97, .95, "continuum %.2f(%.0f)" % (b[0], 100*s0), transform=a.transAxes, ha="right", va="top", fontsize=12)
        a.set_title(("0⁺⁺ glueball", "2⁺⁺ glueball")[i], loc="left", fontsize=13, pad=32); a.set_xlim(-.004, .11); a.set_ylim(*((2.5, 4.5), (4, 6.5))[i]); a.set_xlabel("a²σ (continuum at 0)"); a.set_ylabel("mass / √σ"); a.grid(color="#eeeeee", lw=.8); a.set_axisbelow(True); [a.spines[q].set_visible(False) for q in ("top", "right")]
        t = a.twiny(); t.set_xlim(a.get_xlim()); v = [0, .1, .15, .2, .25, .3]; t.set_xticks([q*q for q in v], [f"{q:g}" for q in v]); t.set_xlabel("a√σ", color=MUT, fontsize=10, labelpad=4); t.tick_params(length=3, labelsize=9.5); [t.spines[q].set_visible(False) for q in ("top", "right", "left", "bottom")]
    h, l = ax[0].get_legend_handles_labels(); fig.legend(h, l, loc="lower center", ncol=3, frameon=False, fontsize=11); fig.subplots_adjust(.06, .23, .98, .85, .16); fig.savefig("glueball_S1080.png", dpi=140)
