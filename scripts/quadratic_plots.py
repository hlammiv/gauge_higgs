#!/usr/bin/env python3
"""Continuum extrapolation of the SU(2) groups' plateau masses, small box only (L sqrt(sigma) < 3.65): linear and quadratic in a^2 sigma with 1 sigma bands -> quadratic_SU2.png, stage43/quadratic_fits.txt.
Three spacings: the quadratic goes through all points (no degrees of freedom). F = change of chi2 from linear to quadratic. "forecast": quadratic error with the planned 4th spacing: 2O, 2I a sqrt(sigma) = .133 with the error of the finest point; 2T .327 (coarser) with that of the coarsest, all 2T errors as for 2O."""
import json, sys, numpy as np; sys.path.insert(0, "scripts"); import plateau_plots as Q; import matplotlib.pyplot as plt
D = Q.D; CQ = "#6a4fb3"; con = ((3.78, .07), (5.45, .11)); fig, ax = plt.subplots(2, 3, figsize=(13, 8.8), sharex=True, sharey="row"); out = []; xm = .1; X = np.linspace(0, xm, 80)
def fit(x, y, e, n): A = np.vander(x, n+1, increasing=True); V = np.linalg.inv(A.T@(A/e[:, None]**2)); p = V@(A.T@(y/e**2)); return p, V, (((y-A@p)/e)**2).sum()
def pts(g, k): return np.array(sorted((d["sq"][0]**2, *Q.mass(d, Q.NM[k])[:2]) for n, d in D.items() if n.split("|")[0] == g and d["L"]*d["sq"][0] < Q.CUT and Q.usable(d, Q.NM[k]))).T
for i, g in enumerate(("2T", "2O", "2I")):
    for k in (0, 1):
        a = ax[k, i]; x, y, e = pts(g, k); tx = []; a.axhspan(con[k][0]-con[k][1], con[k][0]+con[k][1], color="#9a9a9a", alpha=.28, lw=0, label="SU(2) continuum"); a.errorbar(Q.R2[:, 0]**2, Q.R2[:, 1+2*k]/Q.R2[:, 0], Q.R2[:, 2+2*k]/Q.R2[:, 0], fmt="s", ms=4.5, color="#8a8a8a", elinewidth=1.1, zorder=3, label="SU(2), Wilson action"); r = []
        for n, col, nm, ls in ((2, CQ, "quadratic", (0, (5, 2.5))), (1, Q.CS, "linear", "-")):
            p, V, c2 = fit(x, y, e, n); F = np.vander(X, n+1, increasing=True); sd = np.sqrt(np.einsum("ij,jk,ik->i", F, V, F)); a.fill_between(X, F@p-sd, F@p+sd, color=col, alpha=.13, lw=0); a.plot(X, F@p, color=col, lw=1.8, ls=ls, label=nm+" fit in a²σ")
            a.errorbar([-.0012 if n == 1 else -.0034], [p[0]], [V[0, 0]**.5], fmt="D", ms=8, color=col, mec=Q.INK, mew=1.1, elinewidth=1.7, zorder=6, clip_on=True); tx.append(nm+" "+Q.val(p[0], V[0, 0]**.5)); r.append((p, V, c2))
        a.errorbar(x, y, e, fmt="o", ms=8.5, color=Q.INK, mec="white", mew=1.1, elinewidth=1.7, zorder=5, label="discrete group, small box"); ee = pts("2O", k)[2] if g == "2T" else e; f, e4 = (np.append(.327**2, x), np.append(ee[-1], ee)) if g == "2T" else (np.append(.133**2, x), np.append(ee[0], ee)); s4 = [fit(f, f*0, e4, n)[1][0, 0]**.5 for n in (1, 2)]
        out.append(f"{g} {Q.NM[k]}  {tx[1]}  {tx[0]}  curvature {r[0][0][2]:.0f}({r[0][1][2,2]**.5:.0f}) = {r[0][0][2]/r[0][1][2,2]**.5:+.1f} sigma, chi2 linear {r[1][2]:.2f}/1; forecast with 4 spacings: linear ({s4[0]:.2f}) quadratic ({s4[1]:.2f})"); print(out[-1])
        a.text(.97, .97, "\n".join(tx[::-1]), transform=a.transAxes, ha="right", va="top", fontsize=11); a.set_xlim(-.006, xm); a.set_ylim(*((2.4, 6), (2, 10))[k]); a.grid(color="#eeeeee", lw=.8); a.set_axisbelow(True); [a.spines[z].set_visible(False) for z in ("top", "right")]
        if k: a.set_xlabel("a²σ (continuum at 0)")
        else: a.set_title(g, loc="left", fontsize=13, pad=30); t = a.twiny(); t.set_xlim(a.get_xlim()); v = (0, .15, .2, .25, .3); t.set_xticks([z*z for z in v], [f"{z:g}" for z in v]); t.tick_params(length=3, labelsize=9.5); [t.spines[z].set_visible(False) for z in ("top", "right", "left", "bottom")]
for k in (0, 1): ax[k, 0].set_ylabel(Q.PR[k]+" mass / √σ (plateau)", fontsize=12)
h, l = ax[0, 0].get_legend_handles_labels(); fig.legend(h, l, loc="lower center", ncol=5, frameon=False); fig.text(.006, .93, "a√σ →", color=Q.MUT, fontsize=10); fig.subplots_adjust(.058, .12, .985, .905, .07, .09); fig.savefig("quadratic_SU2.png", dpi=130); open("stage43/quadratic_fits.txt", "w").write("\n".join(out)+"\n")
