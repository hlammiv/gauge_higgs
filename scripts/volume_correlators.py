#!/usr/bin/env python3
"""2O at beta = 2.42 on 14^4 and 18^4: glueball correlators with ONE fixed operator combination (best one of the 18^4 data) for both volumes, effective masses, and 18^4 cut into three parts with the statistics of 14^4 -> volume_correlators.png."""
import sys, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, "scripts"); import continuum_points as c, glueball as G
A = c.runs(c.PTS["2O|14"]); B = c.runs(c.PTS["2O|big box"]); err = lambda j: np.sqrt((len(j)-1)*np.mean((j-j.mean(0))**2, 0)); INK, MUT, C1, C2 = "#191919", "#666666", "#c2560c", "#257de0"
def mean(R): w = sum(len(r[1]) for r in R); return [sum(r[i].sum(0) for r in R)/w for i in (1, 2)]
def ana(R, u, k, LT, T=8):
    def ev(R): m = mean(R); q = np.einsum("i,tij,j->t", u, G.corr(*m, k), u); return np.concatenate([q[:7]/q[0], G.eff(G.corr(*m, k), u, LT, 6)])
    J = np.array([ev(R[:i]+R[i+1:]) for i in range(len(R))]); return ev(R), J
plt.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": INK, "xtick.color": MUT, "ytick.color": MUT, "axes.edgecolor": "#bbbbbb"}); fig, ax = plt.subplots(2, 2, figsize=(12.5, 8.6), sharex="col")
print("14^4: files", len(A), "blocks", sum(len(r[0]) for r in A), "| 18^4: files", len(B), "blocks", sum(len(r[0]) for r in B))
for k, nm in ((0, "0⁺⁺"), (1, "2⁺⁺")):
    u = G.best(G.corr(*mean(B), k)); a, Ja = ana(A, u, k, 14); b, Jb = ana(B, u, k, 18); ea, eb = err(Ja), err(Jb); th = [ana([r for i, r in enumerate(B) if (i//2)%3 == s], u, k, 18) for s in range(3)]
    ua = G.best(G.corr(*mean(A), k)); own, Jo = ana(A, ua, k, 14); print(nm)
    for t in range(7): print("  C(%d)/C(0)  14: %.5f(%.5f)  18: %.5f(%.5f)  diff %+.1f sigma" % (t, a[t], ea[t], b[t], eb[t], (b[t]-a[t])/max(np.hypot(ea[t], eb[t]), 1e-12)))
    for t in range(6): print("  a m(%d)  14: %.3f(%.3f)  18: %.3f(%.3f)  diff %+.1f sigma | 18 in three parts: %s | 14, own operators %.3f(%.3f)" % (t, a[7+t], ea[7+t], b[7+t], eb[7+t], (b[7+t]-a[7+t])/np.hypot(ea[7+t], eb[7+t]), " ".join("%.3f(%.3f)" % (x[7+t], err(J)[7+t]) for x, J in th), own[7+t], err(Jo)[7+t]))
    t = np.arange(1, 5 if k == 0 else 4); d = a[t]-b[t]; V = (len(Ja)-1)*np.cov(Ja[:, t].T, bias=True)+(len(Jb)-1)*np.cov(Jb[:, t].T, bias=True); print("  C(1)..C(%d) of both volumes: chi2 of the difference %.1f / %d" % (t[-1], d@np.linalg.solve(V, d), len(t)))
    l, r = ax[k]; t = np.arange(7); l.set_yscale("log")
    for z, e, col, mk, dx, lab in ((a, ea, C1, "^", -.06, f"14⁴ ({sum(len(r[0]) for r in A)} blocks)"), (b, eb, C2, "o", .06, f"18⁴ ({sum(len(r[0]) for r in B)} blocks)")):
        g = (z[:7] > 1.2*e[:7]); l.errorbar(t[g]+dx, z[:7][g], np.minimum(e[:7][g], .999*z[:7][g]), fmt=mk, ms=8, color=col, mec="white", mew=1, elinewidth=1.7, zorder=5, label=lab)
        g = np.isfinite(z[7:]) & (e[7:] < (.35 if k == 0 else .6)) & np.isfinite(e[7:]); r.errorbar(np.arange(6)[g]+dx, z[7:][g], e[7:][g], fmt=mk, ms=8, color=col, mec="white", mew=1, elinewidth=1.7, zorder=5, label=lab)
    for s, (x, J) in enumerate(th):
        e = err(J)[7:]; g = np.isfinite(x[7:]) & (e < (.35 if k == 0 else .6)); r.errorbar(np.arange(6)[g]+.17+.08*s, x[7:][g], e[g], fmt="o", ms=4.5, mfc="white", color=C2, alpha=.65, elinewidth=1, zorder=4, label="18⁴ cut into three equal parts (~530 blocks each)")
    l.set_ylabel(nm+"  C(t) / C(0)"); r.set_ylabel(nm+"  effective mass a·m(t)"); r.set_ylim(*((.55, 1.1), (.9, 2.0))[k])
    for q in (l, r): q.grid(color="#eeeeee", lw=.8); q.set_axisbelow(True); [q.spines[z].set_visible(False) for z in ("top", "right")]
    if k: l.set_xlabel("time distance t"); r.set_xlabel("time distance t (mass from C(t) / C(t+1))")
    else: l.set_title("correlators, same operator on both lattices", loc="left", fontsize=12.5); r.set_title("effective masses", loc="left", fontsize=12.5)
H = {}; [H.setdefault(x, h) for q in fig.axes for h, x in zip(*q.get_legend_handles_labels())]; fig.legend(H.values(), H.keys(), loc="lower center", ncol=3, frameon=False); fig.subplots_adjust(.08, .125, .985, .95, .2, .08); fig.savefig("volume_correlators.png", dpi=130)
