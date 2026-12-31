#!/usr/bin/env python3
"""Continuum plots from stage43/continuum_points.json (scripts/continuum_points.py) and the T_c / sqrt(sigma) table below (docs/stage32, 34, 37, 41) -> glueball_SU2.png, glueball_SU3.png, tc_continuum.png.
Linear in a^2; two actions of one group: one common continuum value, a slope each. References: hep-lat/0404008 (glueballs), hep-lat/0307017 (T_c)."""
import sys, json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = json.load(open("stage43/continuum_points.json")); INK, MUT, C, O = "#191919", "#666666", "#257de0", "#c2560c"; GR = dict(color="#8a8a8a", elinewidth=1.2, zorder=3)
plt.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": INK, "xtick.color": MUT, "ytick.color": MUT, "axes.edgecolor": "#bbbbbb"})
def fit(S):                                                       # S = list of (x, y, e): common value at 0, slope per set
    n = len(S); x, y, e = (np.concatenate([np.asarray(s[k], float) for s in S]) for k in range(3)); w = np.repeat(np.arange(n), [len(s[0]) for s in S]); A = np.c_[np.ones(len(x)), *[x*(w == k) for k in range(n)]]
    V = np.linalg.inv(A.T@(A/e[:, None]**2)); b = V@(A.T@(y/e**2)); return b, V, (((y-A@b)/e)**2).sum(), len(x)-1-n
val = lambda b, s: "%.2f(%.0f)" % (b, 100*s) if s < .995 else "%.1f(%.1f)" % (b, s)
def panel(a, sets, con, X, lab, ref=None, fmt=val):
    b, V, c2, nd = fit([s[:3] for s in sets]); s0 = V[0, 0]**.5; a.axhspan(con[0]-con[1], con[0]+con[1], color="#9a9a9a", alpha=.28, lw=0, label=lab+" continuum")
    if ref is not None: a.errorbar(ref[0], ref[1], ref[2], fmt="s", ms=5, label=lab+", Wilson action", **GR)
    for k, (x, y, e, col, mk, l) in enumerate(sets):
        f = np.c_[np.ones(len(X)), X]; q = [0, k+1]; s = np.sqrt(np.einsum("ij,jk,ik->i", f, V[np.ix_(q, q)], f)); a.fill_between(X, f@b[q]-s, f@b[q]+s, color=col, alpha=.12, lw=0); a.plot(X, f@b[q], color=col, lw=2, ls="-" if nd > 0 else (0, (5, 3)))
        a.errorbar(x, y, e, fmt=mk, ms=9, color=col, mec="white", mew=1.2, elinewidth=1.8, zorder=5, label=l)
    a.errorbar([0], [b[0]], [s0], fmt="D", ms=9, color=INK, mec="white", mew=1.2, elinewidth=1.8, zorder=6, label="continuum value (linear in a²)"); a.text(.97, .95, "continuum "+fmt(b[0], s0)+("\ntwo spacings only" if nd == 0 else ""), transform=a.transAxes, ha="right", va="top", fontsize=11.5)
    a.grid(color="#eeeeee", lw=.8); a.set_axisbelow(True); [a.spines[z].set_visible(False) for z in ("top", "right")]; return b[0], s0, c2, nd
def top(a, v, f, zero="0"): t = a.twiny(); t.set_xlim(a.get_xlim()); t.set_xticks([f(z) for z in v], [f"{z:g}" if z else zero for z in v]); t.tick_params(length=3, labelsize=9.5); [t.spines[z].set_visible(False) for z in ("top", "right", "left", "bottom")]
def finish(fig, name, ncol, rect):
    H = {}; [H.setdefault(l, h) for a in fig.axes for h, l in zip(*a.get_legend_handles_labels())]; fig.legend(H.values(), H.keys(), loc="lower center", ncol=ncol, frameon=False); fig.subplots_adjust(*rect); fig.savefig(name, dpi=130)
def pts(g, k, f=False): q = [d for n, d in D.items() if n.split("|")[0] == g and "box" not in n]; key = ("f" if f else "m")+("0" if k == 0 else "2"); return np.array([d["sq"][0]**2 for d in q]), np.array([d[key][0] for d in q]), np.array([d[key][1] for d in q])
R2 = __import__("importlib").import_module("glueball_meff_su2").R2 if sys.path.insert(0, "scripts") is None else None
R3 = np.array([(.3148,.909,.015,1.52,.05),(.3133,.945,.021,1.57,.06),(.2607,.795,.013,1.279,.022),(.19466,.648,.011,.922,.013),(.1293,.448,.011,.636,.012)]); ref = lambda R, k: (R[:, 0]**2, R[:, 1+2*k]/R[:, 0], R[:, 2+2*k]/R[:, 0]); NM = ("0⁺⁺", "2⁺⁺")
# glueballs, SU(2)
fig, ax = plt.subplots(2, 3, figsize=(13, 8.6), sharex=True, sharey="row"); X = np.linspace(0, .1, 100); joint = {0: [], 1: []}
for i, g in enumerate(("2T", "2O", "2I")):
    for k in (0, 1):
        a = ax[k, i]; x, y, e = pts(g, k, True); x1, y1, e1 = pts(g, k); joint[k].append((x, y, e)); r = panel(a, [(x, y, e, C, "o", "fit to C(2) … C(6)")], ((3.78, .07), (5.45, .11))[k], X, "SU(2)", ref(R2[1:], k)); print(g, NM[k], y.round(2), e.round(2), "continuum %.2f(%.2f) chi2 %.1f/%d" % r, "| C1/C2: %.2f(%.2f) %.1f" % (lambda q: (q[0][0], q[1][0, 0]**.5, q[2]))(fit([(x1, y1, e1)])))
        a.errorbar(x1+.0016, y1, e1, fmt="^", ms=6, mfc="white", color=O, elinewidth=1.2, zorder=4, label="from C(1)/C(2), excited states (not fitted)")
        if g == "2O": d = D["2O|big box"]; q = d[("f0", "f2")[k]]; a.errorbar([d["sq"][0]**2-.0016], [q[0]], [q[1]], fmt="o", ms=9, mfc="white", mew=1.8, color=C, elinewidth=1.6, zorder=4, label="larger box, 18⁴ at β = 2.42 (not fitted)")
        a.set_xlim(-.004, .1); a.set_ylim(*((2.5, 5.2), (3, 8.5))[k])
        if k: a.set_xlabel("a²σ (continuum at 0)")
        else: a.set_title(g, loc="left", fontsize=13, pad=30); top(a, (0, .1, .15, .2, .25, .3), lambda z: z*z)
for k in (0, 1): ax[k, 0].set_ylabel(NM[k]+" mass / √σ", fontsize=12); b, V, c2, nd = fit(joint[k]); print("three groups together", NM[k], "%.2f(%.2f) chi2 %.1f/%d" % (b[0], V[0, 0]**.5, c2, nd))
fig.text(.008, .928, "a√σ →", color=MUT, fontsize=10); finish(fig, "glueball_SU2.png", 3, (.06, .165, .985, .905, .07, .1))
# glueballs, SU(3)
fig, ax = plt.subplots(2, 4, figsize=(15, 8.6), sharex=True, sharey="row"); X = np.linspace(0, .135, 100); A16, A4 = (C, "o", "16-term action"), (O, "^", "4-term action")
for i, (n, gs) in enumerate((("Σ(36×3)", (("S108", A16),)), ("Σ(72×3)", (("S216", A16), ("S216p", A4))), ("Σ(216×3)", (("S648", A16),)), ("Σ(360×3)", (("S1080", A16), ("S1080p", A4))))):
    for k in (0, 1):
        a = ax[k, i]; r = panel(a, [(*pts(g, k), *s) for g, s in gs], ((3.55, .07), (4.78, .09))[k], X, "SU(3)", ref(R3, k)); print(n, NM[k], "continuum %.2f(%.2f) chi2 %.1f/%d" % r, " ".join("%s %.2f(%.2f)" % (g, *(lambda q: (q[0][0], q[1][0, 0]**.5))(fit([pts(g, k)]))) for g, _ in gs)); a.set_xlim(-.006, .135); a.set_ylim(*((2, 6.2), (2.5, 8.5))[k])
        if k: a.set_xlabel("a²σ (continuum at 0)")
        else: a.set_title(n, loc="left", fontsize=13, pad=30); top(a, (0, .15, .2, .25, .3, .35), lambda z: z*z)
for k in (0, 1): ax[k, 0].set_ylabel(NM[k]+" mass / √σ", fontsize=12)
fig.text(.008, .928, "a√σ →", color=MUT, fontsize=10); finish(fig, "glueball_SU3.png", 5, (.05, .135, .985, .905, .08, .1))
# T_c
TC = {"2T": [[(4, .687, .018), (6, .708, .016), (8, .692, .022)]], "2O": [[(4, .716, .021), (6, .695, .012), (8, .699, .010)]], "2I": [[(4, .705, .017), (6, .705, .017), (8, .723, .018)]],
      "Σ(36×3)": [[(4, .601, .068), (5, .679, .035), (6, .623, .030)]], "Σ(72×3)": [None, [(5, .646, .020), (6, .673, .010)], (8, .66, .04)], "Σ(216×3)": [[(4, .635, .030), (5, .607, .024), (6, .669, .029)], [(6, .631, .012), (8, .631, .018)]], "Σ(360×3)": [[(4, .612, .031), (5, .636, .013), (6, .623, .016), (8, .641, .015)], [(6, .635, .011), (8, .60, .04)]]}
RT = {2: ((4, 6, 8), (.6818, .6994, .7008), (.003, .0035, .0034), (.7091, .0036)), 3: ((4, 5, 6, 8), (.6296, .637, .6388, .6421), (.0025, .003, .0032, .0031), (.6462, .0030))}; f3 = lambda b, s: "%.3f(%.0f)" % (b, 1000*s)
fig, ax = plt.subplots(2, 4, figsize=(15, 8.2), sharey="row"); X = np.linspace(0, .067, 50)
for g, S in TC.items():
    N = 2 if g[0] == "2" else 3; a = ax[N-2, list(TC).index(g)-(0 if N == 2 else 3)]; sets = []
    for s, sty in zip(S, (A16 if N == 3 else (C, "o", "discrete group"), A4)):
        if s: T_, y, e = np.array(s, float).T; sets.append((1/T_**2, y, e, *sty))
    T_, y, e, con = RT[N]; r = panel(a, sets, con, X, f"SU({N})", (1/np.array(T_)**2, y, e), f3); print(g, "T_c/sqrt(sigma) %.3f(%.3f) chi2 %.1f/%d" % r)
    if len(S) == 3: a.errorbar([1/64], [S[2][1]], [S[2][2]], fmt="o", ms=9, mfc="white", mew=1.8, color=C, elinewidth=1.6, zorder=4, label="16-term action, preliminary (not fitted)")
    a.set_xlim(-.003, .067); a.set_ylim(*((.62, .80), (.52, .90))[N-2]); a.set_title(g, loc="left", fontsize=13, pad=30); a.set_xlabel("(a T_c)² = 1/T²"); top(a, (0, 8, 6, 5, 4) if N == 3 else (0, 8, 6, 4), lambda z: 1/z**2 if z else 0, "∞")
ax[0, 3].axis("off"); [ax[k, 0].set_ylabel("T_c / √σ", fontsize=12) for k in (0, 1)]; fig.text(.008, .928, "T →", color=MUT, fontsize=10); finish(fig, "tc_continuum.png", 4, (.055, .17, .985, .905, .08, .5))
