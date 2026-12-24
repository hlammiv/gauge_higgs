#!/usr/bin/env python3
"""Phase diagrams of the leading-order discrete action, all seven groups -> phase_diagram_LO_all.png and stage25/summary.txt. Data: stage25/lines.txt (freezing, 8^4), stage23 (Sigma(1080)), heff_union.py (into the crystal), jumps to the flux-rich state (2O, 2I), loops (scaling onset)."""
import sys, re, glob, csv, numpy as np; sys.path.insert(0, "scripts")
import heff_dis as h, heff_union as u, heff_beq as q, heff_lines as l
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK, MUT, BL, OR, GR, PU = "#191919", "#666666", "#257de0", "#f47230", "#00b894", "#8b5cc7"
plt.rcParams.update({"font.size": 10, "text.color": INK, "axes.labelcolor": INK, "xtick.color": MUT, "ytick.color": MUT, "axes.edgecolor": "#bbbbbb"})
NAME = {"2T": "2T", "2O": "2O", "2I": "2I", "S108": "Σ(36×3)", "S216": "Σ(72×3)", "S648": "Σ(216×3)", "S1080": "Σ(360×3)"}; CSV = {"S108": "Sigma(36x3)", "S216": "Sigma(72x3)", "S648": "Sigma(216x3)", "S1080": "Sigma(360x3)"}
BH = {"2T": 2.15468, "2O": 3.18583, "2I": 5.66143, "S108": 2.5623, "S216": 2.97771, "S648": 3.68879, "S1080": 4.04128}
NOSE = {"2T": (1.55, 3.95), "2O": (1.47, 5.95), "2I": (1.2, 11.7), "S108": (4.3, 4.5), "S216": (3.17, 5.19), "S648": (3.3, 5.69), "S1080": (3.19, 7.19)}   # where the frozen phase ends; +-.05-.1 in kappa except Sigma(1080)
BR = {"2T": [(1.6, 3.8)], "2O": [(1.6, 5.35), (2.5, 3.98)], "2I": [(1.5, 9.8)]}   # from hot/cold scans on 6^4 (middle of the hysteresis)
def freeze(g):
    P = {}
    if g == "S1080":
        for f in ("stage23/line.txt", "stage23/line_rerun.txt"): P.update({float(k): float(b) for k, b in re.findall(r"L=8 kappa=([\d.]+) .*?beta_c=([\d.]+)", open(f).read())})
    else:
        for L in "68":
            for k, J, b, e in re.findall(rf"^{g} L={L} kappa=([\d.]+) .*?jump=(\S+) beta_c=([\d.]+)\(([\d.]+)\)", open("stage25/lines.txt").read(), re.M):
                if float(e) < .04 and float(J) > .1 and float(k) >= NOSE[g][0]: P[float(k)] = float(b)
        for k, b in re.findall(r"ok kappa (\S+) b\* \S+ beta_c (\S+)", open(f"stage25/line/auto_{g}.txt").read()): P.setdefault(float(k), float(b))
        P.update(dict(BR.get(g, [])))
    if g == "S108": P.pop(4.2, None); P.pop(3.9, None)
    return np.array(sorted(P.items()))
def jumps(g):
    R = []
    for k in sorted({re.search(r"_k([\d.]+)_b", f)[1] for f in glob.glob(f"stage25/dis/d_{g}_L6_*.done")}, key=float):
        P, _ = l.Fdis(g, k); x = P[:, 3]; i = max(range(8, len(P)-1), key=lambda i: x[i+1]-x[i]); R.append((float(k), (P[i, 0]+P[i+1, 0])/2))
    return np.array(R)
S = {}
for f in glob.glob("stage23/lp_S1080_L12*.out")+glob.glob("stage24/lk*.out")+glob.glob("stage25/loops/*.out"):
    r = q.beq(f)
    if r: S.setdefault((r[0], r[1]), {}).setdefault(r[2], []).append(r[3:])
def onset(N, b0):   # beta where b_eq(chi22) = b0, against kappa/c0, all groups of one SU(N); only where chi23 agrees within .1
    o = []
    for (g, k), d in S.items():
        if h.par(g)[0] != N: continue
        b = sorted(d); v = np.array([np.mean([y[0] for y in d[x]]) for x in b]); w = np.array([np.mean([y[1] for y in d[x]]) for x in b])
        i = next((i for i in range(len(b)-1) if v[i] < b0 <= v[i+1]), None)
        if i is None: continue
        t = (b0-v[i])/(v[i+1]-v[i]); o.append((k/h.par(g)[2], b[i]+t*(b[i+1]-b[i]), (w-v)[i]*(1-t)+(w-v)[i+1]*t))
    return np.array(sorted(o))
ON = {N: [onset(N, b) for b in ((2.2, 2.3) if N == 2 else (5.7, 6.0))] for N in (2, 3)}; out = open("stage25/summary.txt", "w")
for N in ON:
    for b0, o in zip(("2.2/5.7", "2.3/6.0"), ON[N]): print(f"SU({N}) onset {b0}: kappa/c0, beta, chi23-chi22 in b_eq:", " ".join("%.2f:%.2f(%+.2f)" % tuple(x) for x in o), file=out)
fig, axs = plt.subplots(2, 4, figsize=(19, 9.6)); axs = axs.ravel()
for a, g in zip(axs, NAME):
    N, H, c0, g0 = h.par(g); s = 3.4*c0; X = lambda b: np.asarray(b, float)/(np.asarray(b, float)+5); Y = lambda k: np.asarray(k, float)/(np.asarray(k, float)+s)
    kn, bn = NOSE[g]; F = freeze(g); D = np.array([(k, b) for k, b, e, *_ in u.line(g) if k < kn and e[0] > .7]); J = jumps(g) if g in ("2O", "2I") else None; r = u.rc(g)
    if g == "2T": D = np.array([(k, m[0]) for k, m, _ in l.table("2T") if k < kn])
    if J is not None: J = J[J[:, 0] < kn]; m = np.array([b < np.interp(k, D[:, 0], D[:, 1])-.1 for k, b in J]); J = J[m]
    kk = np.geomspace(kn, 400, 200); bf = np.interp(1/kk, np.r_[0, 1/F[::-1, 0], 1/kn], np.r_[BH[g], F[::-1, 1], bn]); lin = lambda k: (k-c0)/g0/r; bc = lin(kk)+(bn-lin(kn))*np.exp(-(kk-kn)/(.25*kn))
    kd = np.r_[D[:, 0], kn]; bd = np.r_[D[:, 1], bn]; ko = np.r_[J[:, 0], D[D[:, 0] > J[-1, 0], 0], kn] if J is not None and len(J) else kd; bo = np.r_[J[:, 1], D[D[:, 0] > J[-1, 0], 1], bn] if J is not None and len(J) else bd
    a.fill_betweenx(np.r_[Y(kk), 1], np.r_[X(bf), X(BH[g])], np.r_[X(bc), 1], color=BL, alpha=.15, lw=0); a.fill_betweenx(np.r_[Y(ko), Y(kk), 1], np.r_[X(bo), X(bc), 1], 1, color=OR, alpha=.13, lw=0)
    B = lambda k: np.where(k < kn, np.interp(k, ko, bo), np.interp(k, kk, bf)); o1, o2 = (o[np.abs(o[:, 2]) < .1] for o in ON[N]); y = np.geomspace(max(o1[0, 0], ko[0]/c0), 2000, 900)*c0; e1, e2 = (np.interp(-c0/y, np.r_[-1/o[:, 0], 0], np.r_[o[:, 1], z]) for o, z in zip((o1, o2), (2.2, 2.3) if N == 2 else (5.7, 6.0))); L = B(y); w = L > e1
    if w.any(): a.fill_betweenx(Y(y), X(e1), X(np.minimum(e2, L)), where=w, color=GR, alpha=.5, lw=0); a.fill_betweenx(Y(y), X(np.minimum(e2, L)), X(L), where=L > e2, color=GR, alpha=.25, lw=0)
    print(f"{NAME[g]}: frozen phase ends at kappa {kn}, beta {bn}; crystal/frozen beta = {1/g0/r:.3f} (kappa - {c0:.4f}); scaling:", f"kappa {y[w].min():.2f} to {'infinity' if w[-1] else '%.2f' % y[w].max()}" if w.any() else "none: disordered region ends before the onset", file=out)
    a.plot(X(bf), Y(kk), color=INK, lw=1.3); a.plot(X(bc), Y(kk), color=INK, lw=1.2, ls="--"); a.plot(X(bd), Y(kd), color=INK, lw=1.3 if J is None else 1, ls="-" if J is None else ":")
    a.plot(X(F[:, 1]), Y(F[:, 0]), "o", ms=5.5, color=BL, mec="white", mew=.7, zorder=5); a.plot(X(D[:, 1]), Y(D[:, 0]), "s", ms=5.5, color=OR, mec="white", mew=.7, zorder=5)
    if J is not None and len(J): a.plot(X(J[:, 1]), Y(J[:, 0]), color=INK, lw=1.3); a.plot(X(J[:, 1]), Y(J[:, 0]), "^", ms=6, color=PU, mec="white", mew=.7, zorder=5)
    a.plot([X(bn)], [Y(kn)], "D", ms=7, color=INK, mec="white", zorder=6); a.plot([X(BH[g])], [1], "*", ms=13, color=INK, mec="white", clip_on=False, zorder=6)
    P = np.array(sorted((float(z["kappa"]), float(z["beta_c"])) for z in csv.DictReader(open("results/betac_all.csv")) if z["group"] == CSV.get(g, g))); a.plot(X(P[:, 1]), Y(P[:, 0]), "x", ms=4, color="#999999", zorder=3)
    a.set_title(NAME[g], loc="left", fontsize=13); a.set_xlim(0, 1); a.set_ylim(0, 1); bt = [0, 2, 4, 6, 10, 20]; kt = [t for t in (0, .1, .2, .5, 1, 2, 3, 5, 10, 20) if Y(t) < .95]; kt = [t for i, t in enumerate(kt) if i == 0 or Y(t)-Y(kt[i-1]) > .055]
    a.set_xticks(list(X(bt))+[1], [f"{b:g}" for b in bt]+["∞"]); a.set_yticks(list(Y(kt))+[1], [f"{k:g}" for k in kt]+["∞"]); a.grid(color="#eeeeee", lw=.7); a.set_axisbelow(True); [a.spines[z].set_visible(False) for z in ("top", "right")]; a.set_xlabel("β"); a.set_ylabel("κ")
    a.text(.14, .55, "confined", ha="center"); a.text(.72 if g == "2I" else .62, .92, "frozen", ha="center"); a.text(.82, .22, "flux crystals" if J is None else "flux-rich,\nthen crystals", ha="center")
from matplotlib.lines import Line2D as Ln; from matplotlib.patches import Patch as Pa
z = axs[-1]; z.axis("off"); mk = lambda m, c, t, s=7: Ln([], [], marker=m, color=c, ls="", ms=s, mec="white" if m != "x" else c, label=t)
z.legend(handles=[mk("o", BL, "freezing line (first order)"), mk("s", OR, "into a perfect crystal (free energy)"), mk("^", PU, "jump into the flux-rich state (2O, 2I)"), mk("D", INK, "end of the frozen phase"), mk("*", INK, "pure discrete group", 13), mk("x", "#999999", "freezing in the full Higgs theory", 5), Ln([], [], color=INK, ls="--", label="frozen → crystal (energies)"), Pa(color=GR, alpha=.5, label="scaling sets in (equivalent β:\n2.2–2.3 SU(2), 5.7–6.0 SU(3))"), Pa(color=GR, alpha=.25, label="scaling regime")], loc="center left", frameon=False, fontsize=10.5, labelspacing=1.1)
fig.suptitle("Leading-order discrete action: phase diagrams of the seven groups", x=.04, ha="left", fontsize=15); fig.subplots_adjust(.04, .06, .985, .92, .2, .27); fig.savefig("phase_diagram_LO_all.png", dpi=110); out.close(); print(open("stage25/summary.txt").read())
