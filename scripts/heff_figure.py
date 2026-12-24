#!/usr/bin/env python3
"""Phase diagram of the leading-order discrete action for Sigma(1080) next to the full Higgs model -> phase_diagram_LO_S1080.png. Data: stage23/line.txt, loops.txt, edge<L>.txt (heff_wedge2.py), results/betac_all.csv"""
import re, csv, os, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
X, Y = lambda b: np.asarray(b, float)/(np.asarray(b, float)+4), lambda k: np.asarray(k, float)/(np.asarray(k, float)+2)
INK, MUT, BL, OR, GR, RD = "#191919", "#666666", "#257de0", "#f47230", "#00b894", "#b0506a"
plt.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": INK, "xtick.color": MUT, "ytick.color": MUT, "axes.edgecolor": "#bbbbbb"})
M = np.array([(float(k), float(b)) for k, b in re.findall(r"L=8 kappa=([\d.]+) .*?beta_c=([\d.]+)", open("stage23/line.txt").read())])
LE = 6 if os.path.exists("stage23/edge6.txt") else 4; t = open(f"stage23/edge{LE}.txt").read()
E = np.array([(float(b), float(k)) for b, k in re.findall(r"^ *([\d.]+) .*?  ([\d.]+) \| a", t, re.M)]+[(float(b), float(k)) for k, b in re.findall(r"kappa (\d): edge beta ([\d.]+)", t)]); E = E[np.argsort(E[:, 0])]
Q = {}
for k, b, v in re.findall(r"kappa (\S+) beta (\S+) .*?b_eq=([\d.]+)", open("stage23/loops.txt").read()): Q.setdefault(float(k), {}).setdefault(float(b), []).append(float(v))
def on(b0):
    o = []
    for k, q in sorted(Q.items()):
        b = sorted(q); v = [np.mean(q[x]) for x in b]
        if v[0] < b0 < v[-1]: o.append((k, np.interp(b0, v, b)))
    return np.array(o)
o1, o2 = on(5.7), on(6.0); print("onset 5.7", o1.round(3).tolist(), "6.0", o2.round(3).tolist(), "edge", E.tolist())
fig, ax = plt.subplots(1, 2, figsize=(14, 7)); bt, kt = [0, 2, 4, 6, 8, 12, 24], [0, 1, 2, 3, 4, 5, 6, 8, 12, 20, 40]
a = ax[0]; m = M[np.argsort(M[:, 1])]; lx = np.r_[X(4.0413), X(m[:, 1])]; ly = np.r_[1, Y(m[:, 0])]
nose = np.array([[7.4, 3.2]]); ex, ey = np.r_[X(nose[:, 0]), X(E[:, 0])], np.r_[Y(nose[:, 1]), Y(E[:, 1])]
bx, by = np.r_[lx, ex], np.r_[ly, ey]; top = X(E[-1, 0]); a.fill_between(np.r_[bx], by, 1, color=BL, alpha=.14, lw=0)
xb = np.r_[np.linspace(E[-1, 0], 60, 60), np.geomspace(61, 1e5, 200)]; p = np.polyfit(E[-4:, 0], E[-4:, 1], 1); xk = E[-1, 1]+p[0]*(xb-E[-1, 0]); a.fill_between(np.r_[X(xb), 1], np.r_[Y(xk), 1], 1, color=BL, alpha=.14, lw=0); a.plot(X(xb), Y(xk), color=INK, lw=1.2, ls=":", label="extrapolated")   # classically the edge is a straight line in (beta, kappa)
a.plot(lx, ly, color=INK, lw=1.4); a.plot(np.r_[lx[-1], ex[:2]], np.r_[ly[-1], ey[:2]], color=INK, lw=1.4, ls=":"); a.plot(ex[1:], ey[1:], color=INK, lw=1.4, ls="--")
a.plot(X(M[:, 1]), Y(M[:, 0]), "o", ms=7, color=BL, mec="white", zorder=5, label="freezing line, 8⁴ (errors smaller than points)"); a.plot(X(E[:, 0]), Y(E[:, 1]), "s", ms=7, color=OR, mec="white", zorder=5, label=f"large-β edge, {LE}⁴ (approximate)")
yy = np.linspace(Y(2.5), Y(o1[-1, 0]), 60); f = lambda o: np.interp(yy, Y(o[:, 0]), X(o[:, 1])); yb = np.linspace(Y(2.5), Y(3.7), 200)
def ext(o): s = np.polyfit(Y(o[-2:, 0]), X(o[-2:, 1]), 1); return np.where(yb <= Y(o[-1, 0]), np.interp(yb, Y(o[:, 0]), X(o[:, 1])), np.polyval(s, yb))
line = lambda y: np.interp(y, ly[::-1], lx[::-1]); L = np.where(yb < Y(3.25), X(7.0), line(yb)); c1, c2 = np.minimum(ext(o1), L), np.minimum(ext(o2), L)
a.fill_betweenx(yb, c1, c2, color=GR, alpha=.45, lw=0, label="scaling sets in (equivalent SU(3) β 5.7–6.0)"); a.fill_betweenx(yb, c2, L, color=GR, alpha=.22, lw=0, label="scaling regime")
a.set_title("Discrete group only: leading-order action", loc="left", fontsize=13, pad=10)
for x, y, s in ((.27, .5, "strong-coupling\nconfined"), (.8, .84, "frozen\nΣ(360×3)"), (.8, .33, "large-β disordered phase\n(artifact of the truncation;\nboundary with the confined\nregion not located)")): a.text(x, y, s, fontsize=12, ha="center", va="center")
a.text(X(4.75), Y(2.05), "below κ = 2.5:\nscaling not measured", fontsize=9.5, color=MUT, ha="center", va="top")
a = ax[1]; P = {}
for r in csv.DictReader(open("results/betac_all.csv")):
    if r["group"] == "Sigma(360x3)" and (r["lattice"] == "8^4" or float(r["kappa"]) in (3, 3.5)): P[float(r["kappa"])] = float(r["beta_c"])
P = np.array(sorted(P.items())); hx, hy = np.r_[1, X(P[:, 1]), X(4.0413)], np.r_[Y(1.64), Y(P[:, 0]), 1]; i = np.argsort(hy); hx, hy = hx[i], hy[i]; y = np.linspace(0, 1, 1500); L = np.where(y < hy[0], 1, np.interp(y, hy, hx))
a.fill_betweenx(y, L, 1, color=BL, alpha=.14, lw=0); a.fill_betweenx(y, np.minimum(X(5.7), L), np.minimum(X(6), L), color=GR, alpha=.45, lw=0); a.fill_betweenx(y, np.minimum(X(6), L), L, color=GR, alpha=.22, lw=0)
a.plot(hx, hy, color=INK, lw=1.4); a.plot(X(P[:, 1]), Y(P[:, 0]), "o", ms=7, color=BL, mec="white", zorder=5); a.plot([1], [Y(1.64)], "D", ms=8, color=INK, mec="white", clip_on=False, zorder=6)
a.set_title("Full theory: SU(3) + (6,0) Higgs", loc="left", fontsize=13, pad=10)
for x, y, s in ((.27, .5, "strong-coupling\nconfined"), (.8, .82, "frozen\nΣ(360×3)"), (.8, .3, "confined, SU(3) scaling")): a.text(x, y, s, fontsize=12, ha="center", va="center")
for a in ax:
    a.plot([X(4.0413)], [1], "*", ms=15, color=INK, mec="white", clip_on=False, zorder=6); a.set_xticks(list(X(bt))+[1], [f"{b:g}" for b in bt]+["∞"]); a.set_yticks(list(Y(kt))+[1], [f"{k:g}" for k in kt]+["∞"]); a.set_xlim(0, 1); a.set_ylim(0, 1)
    a.grid(color="#eeeeee", lw=.8); a.set_axisbelow(True); a.set_xlabel("β (gauge coupling)"); a.set_ylabel("κ (Higgs coupling)"); [a.spines[s].set_visible(False) for s in ("top", "right")]
ax[0].set_xlim(0, 1); h, l = ax[0].get_legend_handles_labels(); fig.legend(h, l, loc="lower center", ncol=5, frameon=False, fontsize=9.8, columnspacing=1.4); fig.subplots_adjust(.06, .15, .98, .93, .15); fig.savefig("phase_diagram_LO_S1080.png", dpi=130)
