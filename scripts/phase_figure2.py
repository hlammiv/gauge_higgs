#!/usr/bin/env python3
"""Phase diagrams with the scaling regime: 2T, zoom on 2T, 2O, 2I and the four SU(3) groups -> phase_diagram_scaling.png. Lines as phase_figure.py; onset of scaling from the Wilson-loop match (stage 9)."""
import re, sys, glob, subprocess, numpy as np
from collections import defaultdict
exec(open("scripts/phase_figure.py").read().split("X, Y =")[0])                      # A, B mixed-phase points; ra, rb ramps
X, Y = lambda b: np.asarray(b, float)/(np.asarray(b, float)+4), lambda k: np.where(np.isinf(np.asarray(k, float)), 1, np.asarray(k, float)/(np.minimum(np.asarray(k, float), 1e300)+2))
S = [(float(a), float(b)) for a, b in re.findall(r"L=8 kappa=(\d+) .*?beta_c=([\d.]+)", run("scripts/stage7b_analyze.py"))]
S += [(5, 5.7686), (6, 5.1573), (4.5, 6.344), (4, 7.196), (3.5, 8.536), (3, 10.84), (2.5, 15.79), (2, 33.97), (1.8, 73.0)]; S = np.array(sorted(set(S)));
O = [(float(a), float(b)) for a, b in re.findall(r"L=8 kappa=(\d+) .*?beta_c=([\d.]+)", run("scripts/global_analyze.py", "2O", "stage12", "s12", "8.8"))] + [(1.25, 6.857), (1.5, 5.796), (2, 4.720), (2.5, 4.217), (3, 3.935), (4, 3.659), (5, 3.529), (6, 3.455)]; O = np.array(sorted(set(O)))   # docs/stage16_2O_result.md
B2, B3 = (2.21, 2.25), (5.53, 5.57)   # onset of scaling: peak of the plaquette derivative of the plain theory with its error (docs/stage46_plan.md C0)
sys.path.insert(0, "scripts"); from lowk_lines import points
def low(g): P = points(); return np.array([(b, *P[g, 12 if (g, 12, b) in P else 8, b][:2]) for b in sorted({k[2] for k in P if k[0] == g})])   # low-kappa freezing points from half-and-half starts, 12^3 x 24 where done, else 8^3 x 16 (docs/stage46_plan.md B)
rs = ramps(run("scripts/phase_analyze.py", "px", "phase1080"), 6); rs = rs[:0]   # ramps are superseded by the free-energy points
E = defaultdict(list)                                                                 # equivalent coupling from chi(2,2)
for l in run("scripts/stage9_analyze.py", "stage9", "stage9_len", "stage9_lor", "stage9b", "stage16", "stage18", "stage46").split("\n"):
    m = re.match(r"(\w+) +([\w.]+) ([\d.]+) \|.*?\|.*?\|.*?\| +([\d.]+)\(([\d.]+)\)", l)
    if m: E[m[1], float(m[2])].append((float(m[3]), float(m[4])))
def onset(g, b):   # beta(kappa) where the equivalent coupling is b; linear in beta between the measured points, extrapolation at most .06 (SU2), .12 (SU3, where the slope is 1)
    o = [(0., b)]
    for (gg, k), v in sorted(E.items()):
        v = np.array(sorted(v))
        if gg != g or len(v) < 2: continue
        i = np.clip(np.searchsorted(v[:, 1], b)-1, 0, len(v)-2); (x0, y0), (x1, y1) = v[i], v[i+1]; x = x0+(b-y0)*(x1-x0)/(y1-y0)
        d = .12 if g[0] == "S" else .06
        if v[0, 0]-d <= x <= v[-1, 0]+d: o.append((k, x)); INSIDE[g, b, k] = v[0, 0]-1e-9 <= x <= v[-1, 0]+1e-9
    return np.array(o)
INSIDE = {}   # True: loops measured on both sides of the onset; False: short extrapolation
def su3(g, b0):   # high kappa: stage 15 free energies; low kappa: stage 18
    P = {float(a): float(b) for a, b in re.findall(r"L=8 kappa=(\d+) .*?beta_c=([\d.]+)", run("scripts/global_analyze.py", g, "stage15", g, b0)) if float(a) >= 8}
    P.update({float(a): float(b) for a, b in re.findall(rf"^{g} kappa=([\d.]+) .*?beta_c=([\d.]+)", LOW, re.M) if float(a) < 8}); P.update(NEAR.get(g, {})); return np.array(sorted(P.items()))
NEAR = {"S108": {2: 12.67, 1.75: 23.07, 1.6: 54.1}, "S216": {2: 21.83, 1.8: 44.2}, "S648": {2: 24.17, 1.8: 43.9}}   # stage 20 (docs/stage20_result.md); S108 kappa = 2: mean of two determinations
LOW = subprocess.run(["python3", "scripts/stage18_analyze.py"], capture_output=True, text=True, env=dict(__import__("os").environ, LL="8")).stdout
INK, MUT = "#191919", "#666666"; BL, OR, GR = "#257de0", "#f47230", "#00b894"; GD = "#00735c"
plt.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": INK, "xtick.color": MUT, "ytick.color": MUT, "axes.edgecolor": "#bbbbbb"})
def line(M, r, kc, binf): p = np.array(sorted([(1., Y(kc))]+[(X(b), Y(k)) for b, k, e in r]+[(X(b), Y(k)) for k, b in M]+[(X(binf), 1.)], key=lambda t: t[1])); return p[:, 0], p[:, 1]
def draw(a, g, M, r, kc, binf, on, name, H):
    lx, ly = line(M, r, kc, binf); y = np.linspace(0, 1, 2001); L = np.where(y < ly[0], 1, np.interp(y, ly, lx)); c = []
    for b in on: o = onset(g, b); print(g, b, [(k, round(x, 3)) for k, x in o]); c.append(np.minimum(np.interp(y, Y(o[:, 0]), X(o[:, 1])), L))
    a.fill_betweenx(y, L, 1, color=BL, alpha=.14, lw=0); a.fill_betweenx(y, c[1], L, color=GR, alpha=.22, lw=0); a.fill_betweenx(y, c[0], c[1], color=GR, alpha=.45, lw=0)
    bm = sum(on)/2; o = onset(g, bm); ok = o[:, 1] <= np.interp(Y(o[:, 0]), ly, lx, left=1)*4/(1-np.minimum(np.interp(Y(o[:, 0]), ly, lx, left=1), 1-1e-9))+1e-9; o = o[ok]; yc = np.linspace(0, 1, 2001); xc = np.interp(yc, Y(o[:, 0]), X(o[:, 1])); m = xc <= L; last = Y(o[-1, 0])
    a.plot(xc[m & (yc <= last)], yc[m & (yc <= last)], color=GD, lw=1.2, zorder=3.4); a.plot(xc[m & (yc >= last)], yc[m & (yc >= last)], color=GD, lw=1.2, ls=(0, (3, 2)), zorder=3.4, label="onset continued straight (not measured)")
    inn = np.array([k == 0 or INSIDE[g, bm, k] for k in o[:, 0]]); print(g, "onset points", [(float(k), round(float(x), 3), "measured" if i else "extrapolated") for (k, x), i in zip(o, inn)])
    for w, fc, lb in ((inn, GD, "scaling onset: loops on both sides"), (~inn, "white", "scaling onset: short extrapolation in β")): a.plot(X(o[w, 1]), Y(o[w, 0]), "^", ms=7, color=fc, mec=GD if fc == "white" else "white", mew=1.3 if fc == "white" else .8, zorder=5.5, clip_on="enlarged" in name, label=lb)
    a.plot(lx, ly, color=INK, lw=1.3, zorder=3); a.plot(X(M[:, 1]), Y(M[:, 0]), "o", ms=7, color=BL, mec="white", zorder=5, label="β_c measured (errors smaller than points)")
    a.errorbar(X(r[:, 0]), Y(r[:, 1]), yerr=[Y(r[:, 1])-Y(r[:, 1]-r[:, 2]), Y(r[:, 1]+r[:, 2])-Y(r[:, 1])], fmt="s", ms=6, color=OR, mec="white", lw=1.4, zorder=4, label="κ_c measured, half-and-half starts (errors smaller than points)")
    a.plot([1], [Y(kc)], "D", ms=8, color=INK, mec="white", clip_on=False, zorder=6, label="β = ∞ end"); a.plot([X(binf)], [1], "*", ms=15, color=INK, mec="white", clip_on=False, zorder=6, label="κ = ∞ end")
    a.set_title(name, loc="left", fontsize=13, pad=10)
def ticks(a, bt, kt, xl, yl):
    a.set_xticks(X(bt), [f"{b:g}" for b in bt]); a.set_yticks(Y(kt), [f"{k:g}" for k in kt]); a.set_xlim(*xl); a.set_ylim(*yl); a.grid(color="#eeeeee", lw=.8); a.set_axisbelow(True); a.set_xlabel("β (gauge coupling)"); a.set_ylabel("κ (Higgs coupling)")
    if yl[1] == 1: a.set_yticks(list(Y(kt))+[1], [f"{k:g}" for k in kt]+["∞"])
    if xl[1] == 1: a.set_xticks(list(X(bt))+[1], [f"{b:g}" for b in bt]+["∞"])
    [a.spines[s].set_visible(False) for s in ("top", "right")]
if __name__ == "__main__":
    fig, ax = plt.subplots(4, 2, figsize=(13, 22.6)); A2 = np.vstack([A[A[:, 0] > 3][:, :2], [[1.5, 3.944], [1.75, 3.509], [2, 3.223], [2.5, 2.873], [3, 2.678]]]); T = (A2[np.argsort(A2[:, 0])], low("2T"), .5065, 2.1547, B2); KT = [0, .5, 1, 2, 3, 4, 6, 8, 12, 20, 40]
    draw(ax[0, 0], "2T", *T, "SU(2) + spin-3 Higgs → 2T", "2T"); draw(ax[0, 1], "2T", *T, "2T enlarged: a narrow scaling strip remains at large κ", "2T")
    draw(ax[1, 0], "2O", O, low("2O"), .5125, 3.1862, B2, "SU(2) + spin-4 Higgs → 2O", "2O"); draw(ax[1, 1], "2I", B[:, :2], low("2I"), .5485, 5.6614, B2, "SU(2) + spin-6 Higgs → 2I", "2I"); draw(ax[2, 0], "S1080", S, rs, 1.64, 4.0413, B3, "SU(3) + (6,0) Higgs → Σ(360×3)", "S")
    KS = [0, 1, 2, 3, 4, 5, 6, 8, 12, 20, 40]; BS = [0, 2, 4, 6, 8, 12, 24, 40]; Z = np.zeros((0, 3))
    for a, g, b0, rep, kc, binf, nm in ((ax[2, 1], "S108", "6", "(2,2)", 1.48, 2.5623, "Σ(36×3)"), (ax[3, 0], "S216", "6.5", "(4,1)", 1.625, 2.9777, "Σ(72×3)"), (ax[3, 1], "S648", "8", "(3,3)", 1.58, 3.6888, "Σ(216×3)")):
        M = su3(g, b0); print(g, M.round(3).tolist()); draw(a, g, M, Z, kc, binf, B3, f"SU(3) + {rep} Higgs → {nm}", g); ticks(a, BS, KS, (0, 1), (0, 1))
        for x, y, w in ((.2, .45, "strong-coupling\nconfined"), (.8, .2, "confined, SU(3) scaling"), (.75, .8, f"frozen\n{nm} gauge theory")): a.text(x, y, w, fontsize=12, ha="center", va="center", zorder=7)
    for a in (ax[0, 0], ax[1, 0], ax[1, 1]): ticks(a, [0, 1, 2, 3, 4, 6, 8, 12, 24], KT, (0, 1), (0, 1))
    ticks(ax[2, 0], [0, 2, 4, 6, 8, 12, 24, 40], [0, 1, 2, 3, 4, 5, 6, 8, 12, 20, 40], (0, 1), (0, 1)); ticks(ax[0, 1], [2.0, 2.1, 2.2, 2.3, 2.4, 2.5, 2.6, 2.7], [3, 4, 6, 8, 12, 20, 40, 80], (X(2.0), X(2.75)), (Y(2.7), 1))
    def t(a, x, y, s, **k): a.text(x, y, s, fontsize=k.pop("fs", 12), ha="center", va="center", zorder=7, **k)
    t(ax[0, 0], .16, .55, "strong-coupling\nconfined"); t(ax[0, 0], .62, .13, "confined, SU(2) scaling"); t(ax[0, 0], .75, .72, "frozen\n2T gauge theory")
    t(ax[0, 1], X(2.088), Y(3.4), "strong-coupling\nconfined", fs=11); t(ax[0, 1], X(2.49), Y(3.05), "SU(2) scaling"); t(ax[0, 1], X(2.55), Y(12), "frozen\n2T gauge theory")
    t(ax[1, 1], .16, .55, "strong-coupling\nconfined"); t(ax[1, 1], .475, .55, "confined,\nSU(2)\nscaling"); t(ax[1, 1], .82, .72, "frozen\n2I gauge theory")
    t(ax[2, 0], .24, .55, "strong-coupling\nconfined"); t(ax[2, 0], .8, .3, "confined, SU(3) scaling"); t(ax[2, 0], .8, .85, "frozen\nΣ(360×3) gauge theory")
    t(ax[1, 0], .16, .55, "strong-coupling\nconfined"); t(ax[1, 0], .66, .12, "confined, SU(2) scaling"); t(ax[1, 0], .78, .72, "frozen\n2O gauge theory")
    from matplotlib.patches import Patch
    h, l = ax[0, 0].get_legend_handles_labels(); h += [Patch(color=GR, alpha=.45), Patch(color=GR, alpha=.22)]; l += ["scaling sets in (plain-theory β 2.23; SU(3) 5.55)", "scaling regime"]
    fig.legend(h, l, loc="center", bbox_to_anchor=(.5, .02), ncol=3, frameon=False, fontsize=11); fig.subplots_adjust(.06, .065, .98, .98, .16, .28); fig.savefig("phase_diagram_scaling.png", dpi=150)
