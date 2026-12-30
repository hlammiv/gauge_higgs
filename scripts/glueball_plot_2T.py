#!/usr/bin/env python3
"""2T glueball masses against a^2 sigma with the continuum extrapolation -> glueball_2T.png. First 6 of 20 blocks dropped; SU(2): hep-lat/0404008."""
import glob, re, sys, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, "scripts"); import glueball as G; G.SKIP = 6
R2 = np.array([(.3667,1.212,.022,1.95,.09),(.2879,.994,.018,1.56,.05),(.2879,1.015,.013,1.562,.029),(.2388,.834,.013,1.340,.027),(.1768,.658,.010,.954,.013)]); CON = {"0++": (3.78, .07), "2++": (5.45, .11)}
P = []
for p in sorted(set(re.sub(r"_r\d+\.out", "", f) for f in glob.glob("stage35/G_2T_*.out")))+["stage38/G_2T_18_1.24"]: o = G.analyse("+".join(sorted(glob.glob(p+"_r*.out"))))[5]; P.append(o)
x = np.array([o["sig"][0]**2 for o in P]); INK, MUT, C = "#191919", "#666666", "#257de0"
plt.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": INK, "xtick.color": MUT, "ytick.color": MUT, "axes.edgecolor": "#bbbbbb"})
fig, ax = plt.subplots(1, 2, figsize=(11.5, 5.4)); X = np.linspace(0, .088, 100)
for a, (c, k, nm) in zip(ax, (("0++", 1, "0⁺⁺ glueball"), ("2++", 3, "2⁺⁺ glueball"))):
    y, e = np.array([o[c][2][1] for o in P]), np.array([o[c][3][1] for o in P]); y2, e2 = np.array([o[c][2][2] for o in P]), np.array([o[c][3][2] for o in P])
    A = np.c_[np.ones(3), x]; V = np.linalg.inv(A.T@(A/e[:, None]**2)); b = V@(A.T@(y/e**2)); f = np.c_[np.ones(100), X]; s = np.sqrt(np.einsum("ij,jk,ik->i", f, V, f)); print(c, y.round(2), e.round(2), "continuum %.2f(%.2f)" % (b[0], V[0, 0]**.5), "chi2 %.1f" % (((y-A@b)/e)**2).sum())
    a.fill_between(X, f@b-s, f@b+s, color=C, alpha=.13, lw=0); a.plot(X, f@b, color=C, lw=2, label="2T fit, linear in a²σ")
    a.errorbar(x, y, e, fmt="o", ms=9, color=C, mec="white", mew=1.2, elinewidth=1.8, zorder=5, label="2T, distance 1 (used in the fit)"); a.errorbar(x+.0012, y2, e2, fmt="o", ms=7, mfc="white", color=C, elinewidth=1, alpha=.75, zorder=4, label="2T, distance 2")
    a.errorbar(R2[:, 0]**2, R2[:, k]/R2[:, 0], R2[:, k+1]/R2[:, 0], fmt="s", ms=5, color="#8a8a8a", elinewidth=1.2, zorder=3, label="SU(2) lattice results")
    a.errorbar([0], [b[0]], [V[0, 0]**.5], fmt="D", ms=9, color=C, mec="white", mew=1.2, elinewidth=1.8, zorder=6, clip_on=False, label="2T continuum"); a.errorbar([-.0025], [CON[c][0]], [CON[c][1]], fmt="*", ms=10, color=INK, mec="white", elinewidth=1.8, zorder=6, label="SU(2) continuum")
    a.annotate("%.2f(%.0f)" % (b[0], 100*V[0, 0]**.5), (0, b[0]), xytext=(9, 12 if c == "0++" else -20), textcoords="offset points", fontsize=11)
    a.set_title(nm, loc="left", fontsize=13, pad=32); a.set_xlim(-.005, .088); a.set_ylim(*((2.5, 5.5) if c == "0++" else (3.5, 7.5))); a.set_xlabel("a²σ (lattice spacing squared; continuum at 0)"); a.set_ylabel("mass / √σ"); a.grid(color="#eeeeee", lw=.8); a.set_axisbelow(True); [a.spines[q].set_visible(False) for q in ("top", "right")]
    t = a.twiny(); t.set_xlim(a.get_xlim()); v = [0, .1, .15, .2, .25, .29]; t.set_xticks([q*q for q in v], [f"{q:g}" for q in v]); t.set_xlabel("a√σ", color=MUT, fontsize=10, labelpad=4); t.tick_params(length=3, labelsize=9.5); [t.spines[q].set_visible(False) for q in ("top", "right", "left", "bottom")]
h, l = ax[0].get_legend_handles_labels(); fig.legend(h, l, loc="lower center", ncol=3, frameon=False, fontsize=10.5); fig.subplots_adjust(.06, .25, .98, .84, .16); fig.savefig("glueball_2T.png", dpi=150)
