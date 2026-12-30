#!/usr/bin/env python3
"""Effective masses of the glueballs for 2T, 2O, 2I at three spacings -> glueball_meff_SU2_0pp.png, _2pp.png. Points: ln C(t)/C(t+1) (cosh form); band: one-state fit to C(2)..C(6). Finished runs, first 6 of 20 blocks dropped. Dashed: published SU(2), Wilson action, linear between their points (hep-lat/0404008)."""
import sys, glob, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, "scripts"); import glueball as G, torelon as T; from glueball_fit import one; G.SKIP = 6
from concurrent.futures import ProcessPoolExecutor
R2 = np.array([(.3667,1.212,.022,1.95,.09),(.2879,.994,.018,1.56,.05),(.2879,1.015,.013,1.562,.029),(.2388,.834,.013,1.340,.027),(.1768,.658,.010,.954,.013)])
def run(a):
    g, L = a; fs = [f for d in (35, 38, 42) for f in sorted(glob.glob(f"stage{d}/G_{g}_{L}_*_r*.out")) if glob.glob(f[:-4]+".done")]; F = "+".join(fs); _, L, LT, s, cc, tb = T.load(F); B, O = G.load(F); n = len(B); tb = tb.reshape(-1, 20, *tb.shape[1:])[:, 6:].reshape(-1, *tb.shape[1:]); jk = lambda x: (x.sum(0)-x)/(n-1); jB, jO, jT = jk(B), jk(O), jk(tb); err = lambda J: np.sqrt((n-1)*np.nanmean((J-np.nanmean(J, 0))**2, 0))
    m, v = T.mass(tb.mean(0), LT); sg = np.sqrt(abs(T.sig(m[2], L))); js = np.array([np.sqrt(abs(T.sig(T.mass(x, LT, v)[0][2], L))) for x in jT]); o = {"n": len(fs), "sg": sg}
    for k in (0, 1):
        C = G.corr(B.mean(0), O.mean(0), k); w = G.best(C); pr = lambda C: np.einsum("i,tij,j->t", w, C, w); c0 = pr(C)[0]; c = pr(C)/c0; J = np.array([pr(G.corr(jB[i], jO[i], k)) for i in range(n)])/c0; S = (n-1)*np.cov(J.T, bias=True); me = G.eff(C, w, LT, 6)/sg; Je = np.array([G.eff(G.corr(jB[i], jO[i], k), w, LT, 6) for i in range(n)])/js[:, None]
        t = np.arange(2, 7); W = np.linalg.cholesky(np.linalg.inv(S[np.ix_(t, t)])).T; M, x2 = one(c[t], W, t, LT); j = np.array([one(z[t], W, t, LT)[0] for z in J])/js; o[k] = me, err(Je), M/sg, err(j), x2
    return a, o
if __name__ == "__main__":
    gs = ("2T", "2O", "2I"); Ls = (12, 14, 18)
    with ProcessPoolExecutor(5) as ex: D = dict(ex.map(run, [(g, L) for L in Ls[::-1] for g in gs]))
    INK, MUT, C = "#191919", "#666666", "#257de0"; plt.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": INK, "xtick.color": MUT, "ytick.color": MUT, "axes.edgecolor": "#bbbbbb"})
    for k, (nm, fn, yl) in enumerate((("0⁺⁺ glueball", "0pp", (2.4, 5.4)), ("2⁺⁺ glueball", "2pp", (3, 8.5)))):
        fig, ax = plt.subplots(3, 3, figsize=(13, 10), sharex=True, sharey=True)
        for i, g in enumerate(gs):
            for j, L in enumerate(Ls):
                a, o = ax[i, j], D[g, L]; me, e, M, dM, x2 = o[k]; t = np.arange(6); ok = np.isfinite(me) & (e < 2.5)
                Rx = R2[np.argsort(R2[:, 0])]; ref = np.interp(o["sg"], Rx[:, 0], Rx[:, 1+2*k]/Rx[:, 0]); a.axhline(ref, color="#8a8a8a", ls="--", lw=1.4, label="SU(2) at the same spacing (published)")
                a.fill_between([1.9, 6.1], M-dM, M+dM, color=C, alpha=.18, lw=0); a.plot([1.9, 6.1], [M, M], color=C, lw=2, label="fit to C(2) … C(6)")
                a.errorbar((t+.5)[ok], me[ok], e[ok], fmt="o", ms=8, color=C, mec="white", mew=1.1, elinewidth=1.7, zorder=5, label="effective mass from C(t), C(t+1)"); h = (t < 1) & ok; a.plot((t+.5)[h], me[h], "o", ms=8, mfc="white", mec=C, zorder=6)
                a.set_title("a√σ = %.3f, %d runs: %.2f(%.0f), χ² %.1f/3" % (o["sg"], o["n"], M, 100*dM, x2), loc="left", fontsize=11); a.set_xlim(0, 6.2); a.set_ylim(*yl); a.set_xticks(range(7)); a.grid(color="#eeeeee", lw=.8); a.set_axisbelow(True); [a.spines[q].set_visible(False) for q in ("top", "right")]
                if j == 0: a.set_ylabel(f"{g}\nmass / √σ", fontsize=12)
                if i == 2: a.set_xlabel("t (lattice steps)")
                print(g, L, nm[:3], o["n"], "%.4f" % o["sg"], me.round(2), e.round(2), "fit %.2f(%.2f) %.1f/3 ref %.2f" % (M, dM, x2, ref))
        fig.suptitle(nm+": effective masses, coarse to fine from left to right", x=.07, ha="left", fontsize=14); h, l = ax[0, 0].get_legend_handles_labels(); fig.legend(h, l, loc="lower center", ncol=3, frameon=False); fig.subplots_adjust(.075, .1, .985, .915, .06, .17); fig.savefig(f"glueball_meff_SU2_{fn}.png", dpi=120); plt.close(fig)
