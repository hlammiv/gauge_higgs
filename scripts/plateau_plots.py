#!/usr/bin/env python3
"""Plateau masses (stage43/plateaus.json, scripts/plateaus.py) against a^2 sigma, small and large boxes extrapolated separately -> plateau_SU2.png, plateau_SU3.png; effective masses with fit bands -> plateau_eff_SU2.png.
Fit range: 0++ from the first t >= 2 with t a sqrt(sigma) > .365 (t = 3 on the finest SU(2) lattices), 2++ from t = 2; to the last t with signal/noise > 3 (at least 3). Error scaled by sqrt(chi2/dof) if > 1.
Extrapolation per group: y = c_box + s_action x, two boxes share the slope of an action. Small box: L sqrt(sigma) < 3.65."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = json.load(open("stage43/plateaus.json")); INK, MUT, CS, CL = "#191919", "#666666", "#c2560c", "#257de0"; NM = ("0++", "2++"); PR = ("0⁺⁺", "2⁺⁺"); CUT = 3.65
plt.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": INK, "xtick.color": MUT, "ytick.color": MUT, "axes.edgecolor": "#bbbbbb"})
def tmin(d, k): return 2 if k == "2++" else max(2, int(np.ceil(.365/d["sq"][0]-1e-9)))
def mass(d, k): t = min(tmin(d, k), d[k]["tmax"]-1); f = d[k]["fits"][str(t)]; return f[0], f[1]*max(1, (f[2]/f[3])**.5 if f[3] else 1), t
val = lambda b, s: "%.2f(%.0f)" % (b, 100*s) if s < .995 else "%.1f(%.1f)" % (b, s)
R2 = np.array([[.3018, .3018]]) ; import sys; sys.path.insert(0, "scripts"); from glueball_meff_su2 import R2
R3 = np.array([(.3148,.909,.015,1.52,.05),(.3133,.945,.021,1.57,.06),(.2607,.795,.013,1.279,.022),(.19466,.648,.011,.922,.013),(.1293,.448,.011,.636,.012)])
def usable(d, k): z = d[k]["eff"][min(tmin(d, k), d[k]["tmax"]-1)]; return np.isfinite(z).all() and z[1] < .5*z[0]   # signal still there at the first fitted distance
def figure(groups, name, con, R, N, xm, yl, w):
    fig, ax = plt.subplots(2, len(groups), figsize=(w, 8.8), sharex=True, sharey="row", squeeze=False)
    for i, (title, acts) in enumerate(groups):
        for k in (0, 1):
            a = ax[k, i]; P = [(d["sq"][0]**2, *mass(d, NM[k])[:2], j, int(d["L"]*d["sq"][0] > CUT)) for n, d in D.items() for j, g in enumerate(acts) if n.split("|")[0] == g and usable(d, NM[k])]; x, y, e, j, b = np.array(P).T; bs = sorted(set(b)); js = sorted(set(j))
            A = np.c_[tuple([(b == q)*1. for q in bs]+[x*(j == q) for q in js])]; V = np.linalg.inv(A.T@(A/e[:, None]**2)); p = V@(A.T@(y/e**2)); c2, nd = (((y-A@p)/e)**2).sum(), len(y)-len(p); X = np.linspace(0, xm, 60); tx = []
            a.axhspan(con[k][0]-con[k][1], con[k][0]+con[k][1], color="#9a9a9a", alpha=.28, lw=0, label=f"SU({N}) continuum"); a.errorbar(R[:, 0]**2, R[:, 1+2*k]/R[:, 0], R[:, 2+2*k]/R[:, 0], fmt="s", ms=4.5, color="#8a8a8a", elinewidth=1.1, zorder=3, label=f"SU({N}), Wilson action")
            for m, q in enumerate(bs):
                col = CL if q else CS; lab = "large box, L√σ = 3.7–4.5" if q else "small box, L√σ = 3.1–3.6"
                for z, r in enumerate(js):
                    s = (b == q) & (j == r); f = np.zeros((60, len(p))); f[:, m] = 1; f[:, len(bs)+z] = X
                    if s.any():
                        a.plot(X, f@p, color=col, lw=1.8, ls="-" if r == 0 else (0, (5, 2.5)), zorder=2); sd = np.sqrt(np.einsum("ij,jk,ik->i", f, V, f)); a.fill_between(X, f@p-sd, f@p+sd, color=col, alpha=.09, lw=0)
                        a.errorbar(x[s], y[s], e[s], fmt="o^"[int(r)], ms=8.5, color=col, mec="white", mew=1.1, elinewidth=1.7, zorder=5, label=lab+("" if N == 2 else (", 16-term action", ", 4-term action")[int(r)]))
                s0 = V[m, m]**.5; a.errorbar([(-1 if q else -.0)*xm*.018], [p[m]], [s0], fmt="D", ms=8, color=col, mec=INK, mew=1.1, elinewidth=1.7, zorder=6, label="continuum value of that box"); tx.append(("large " if q else "small ")+val(p[m], s0)+(" (1 point)" if (b == q).sum() == 1 else ""))
            print(title, NM[k], "|", " ".join("%.3f:%.2f(%.2f)%s" % (xx**.5, yy, ee, "L" if bb else "S") for xx, yy, ee, _, bb in P), "|", "; ".join(tx), "chi2 %.1f/%d" % (c2, nd), "| large - small %.2f(%.2f)" % (p[1]-p[0], (V[0, 0]+V[1, 1]-2*V[0, 1])**.5) if len(bs) == 2 else "")
            a.text(.97, .97, "\n".join(tx), transform=a.transAxes, ha="right", va="top", fontsize=11); a.set_xlim(-.05*xm, xm); a.set_ylim(*yl[k]); a.grid(color="#eeeeee", lw=.8); a.set_axisbelow(True); [a.spines[z].set_visible(False) for z in ("top", "right")]
            if k: a.set_xlabel("a²σ (continuum at 0)")
            else: a.set_title(title, loc="left", fontsize=13, pad=30); t = a.twiny(); t.set_xlim(a.get_xlim()); v = (0, .15, .2, .25, .3)+((.35,) if xm > .125 else ()); t.set_xticks([z*z for z in v], [f"{z:g}" for z in v]); t.tick_params(length=3, labelsize=9.5); [t.spines[z].set_visible(False) for z in ("top", "right", "left", "bottom")]
    for k in (0, 1): ax[k, 0].set_ylabel(PR[k]+" mass / √σ (plateau)", fontsize=12)
    H = {}; [H.setdefault(l, h) for a in ax.flat for h, l in zip(*a.get_legend_handles_labels())]; fig.legend(H.values(), H.keys(), loc="lower center", ncol=3 if N == 2 else 4, frameon=False); fig.text(.006, .93, "a√σ →", color=MUT, fontsize=10); fig.subplots_adjust(.75/w, .145, .985, .905, .07, .09); fig.savefig(name, dpi=130)
if __name__ == "__main__":
    figure((("2T", ("2T",)), ("2O", ("2O",)), ("2I", ("2I",))), "plateau_SU2.png", ((3.78, .07), (5.45, .11)), R2, 2, .115, ((2.4, 5.4), (3, 8.6)), 13)
    figure((("Σ(36×3)", ("S108",)), ("Σ(72×3)", ("S216", "S216p")), ("Σ(216×3)", ("S648", "S648p")), ("Σ(360×3)", ("S1080", "S1080p"))), "plateau_SU3.png", ((3.55, .07), (4.78, .09)), R3, 3, .13, ((1, 7), (1, 10)), 15)
    fig, ax = plt.subplots(2, 3, figsize=(13, 8.4), sharex=True, sharey="row")
    for i, g in enumerate(("2T", "2O", "2I")):
        for k in (0, 1):
            a = ax[k, i]; q = sorted([(d["sq"][0], n, d) for n, d in D.items() if n.split("|")[0] == g], reverse=True, key=lambda z: z[0]); cols = ("#0a2342", "#0b4f9e", "#3f8fe6", "#94c0f2"); lcol = ("#6b2c03", "#c2560c", "#f0a061", "#f7cda8", "#fbe3d0"); a.axhspan(*((3.71, 3.85), (5.34, 5.56))[k], color="#9a9a9a", alpha=.28, lw=0, label="SU(2) continuum")
            sm = [z for z in q if z[2]["L"]*z[0] < CUT]+[z for z in q if z[2]["L"]*z[0] > CUT]
            for h, (s, n, d) in enumerate(sm):
                lg = d["L"]*s > CUT; col = lcol[h-sum(z[2]['L']*z[0] <= CUT for z in sm)] if lg else cols[h]; f = np.array([(t*s, *z) for t, z in enumerate(d[NM[k]]["eff"]) if np.isfinite(z).all() and z[1] < (.7, 1.1)[k]]); a.errorbar(f[:, 0]+.006*h, f[:, 1], f[:, 2], fmt="o" if not lg else "^", ms=7, color=col, mec="white", mew=1, elinewidth=1.5, zorder=4, label=f"{d['L']}⁴, a√σ = {s:.3f}"+(", large box" if lg else ""))
                if not usable(d, NM[k]): continue
                m, e, t0 = mass(d, NM[k]); a.fill_between([t0*s, (d[NM[k]]["tmax"]-1)*s+.03], m-e, m+e, color=col, alpha=.22, lw=0)
            a.set_ylim(*((2.4, 5), (3.4, 7))[k]); a.set_xlim(-.03, 1); a.grid(color="#eeeeee", lw=.8); a.set_axisbelow(True); [a.spines[z].set_visible(False) for z in ("top", "right")]
            if k: a.set_xlabel("t √σ")
            else: a.set_title(g, loc="left", fontsize=13); a.legend(frameon=False, fontsize=9.5, loc="upper right")
    for k in (0, 1): ax[k, 0].set_ylabel(PR[k]+" effective mass / √σ", fontsize=12)
    fig.text(.5, .008, "bands: plateau fits, drawn over their range", ha="center", color=MUT, fontsize=10.5); fig.subplots_adjust(.06, .09, .985, .95, .07, .07); fig.savefig("plateau_eff_SU2.png", dpi=130)
