#!/usr/bin/env python3
"""Effective masses / sqrt(sigma) of all points in stage43/plateaus.json with the plateau fits as bands -> effmass_SU2.png, effmass_SU3.png. Rows: 0++ small, large box, 2++ small, large box. Shade: lattice spacing (light = fine); triangles: 4-term action."""
import sys; sys.path.insert(0, "scripts"); from plateau_plots import *
SEQ = ("#0a2342", "#0b4f9e", "#3f8fe6", "#8fbdf2"); LEQ = ("#5a2402", "#c2560c", "#ee9a55", "#f5c39c")
def shades(n, c):
    from matplotlib.colors import LinearSegmentedColormap as M; m = M.from_list("x", c); return [m(i/max(1, n-1)) for i in range(n)]
def eff(groups, name, con, N, yl, cut, w):
    fig, ax = plt.subplots(4, len(groups), figsize=(w, 17), sharex=True, sharey="row")
    for i, (title, acts) in enumerate(groups):
        for r in range(4):
            a = ax[r, i]; k, lg = r//2, r % 2; Q = sorted([(d["sq"][0], acts.index(n.split("|")[0]), d) for n, d in D.items() if n.split("|")[0] in acts and int(d["L"]*d["sq"][0] > CUT) == lg], key=lambda z: -z[0]); cols = shades(len(Q), LEQ if lg else SEQ)
            a.axhspan(con[k][0]-con[k][1], con[k][0]+con[k][1], color="#9a9a9a", alpha=.35, lw=0)
            for h, ((s, act, d), col) in enumerate(zip(Q, cols)):
                f = np.array([(t*s, *z) for t, z in enumerate(d[NM[k]]["eff"]) if np.isfinite(z).all() and z[1] < cut[k]]).reshape(-1, 3); a.errorbar(f[:, 0]+.007*h, f[:, 1], f[:, 2], fmt="o^"[act], ms=6.5, color=col, mec="white", mew=.9, elinewidth=1.5, zorder=4, label=f"{d['L']}⁴, a√σ = {s:.3f}")
                if usable(d, NM[k]): m, e, t0 = mass(d, NM[k]); a.fill_between([t0*s-.01, (d[NM[k]]["tmax"]-1)*s+.03], m-e, m+e, color=col, alpha=.2, lw=0)
            a.set_ylim(*yl[k]); a.set_xlim(-.04, 1.02); a.grid(color="#eeeeee", lw=.8); a.set_axisbelow(True); [a.spines[z].set_visible(False) for z in ("top", "right")]
            a.legend(frameon=False, fontsize=8.6, loc="lower left", bbox_to_anchor=(-.03, 1.0), ncol=2, handletextpad=.1, columnspacing=.8, labelspacing=.25, borderaxespad=.1)
            if r == 3: a.set_xlabel("t √σ")
            if i == 0: a.set_ylabel(PR[k]+f" effective mass / √σ\n{'large' if lg else 'small'} box", fontsize=12)
            if r == 0: fig.text(a.get_position().x0, 0, "")
    fig.subplots_adjust(1./w, .055, .99, .925, .07, .36)
    for i, (title, _) in enumerate(groups): fig.text(ax[0, i].get_position().x0, .982, title, fontsize=15, va="top")
    fig.text(.5, .008, f"grey: SU({N}) continuum; coloured bands: plateau fits, drawn over their range; darker = coarser lattice"+("; circles 16-term, triangles 4-term action" if N == 3 else ""), ha="center", color=MUT, fontsize=10.5); fig.savefig(name, dpi=110)
eff((("2T", ("2T",)), ("2O", ("2O",)), ("2I", ("2I",))), "effmass_SU2.png", ((3.78, .07), (5.45, .11)), 2, ((2.4, 5.2), (3.4, 7.2)), (.7, 1.1), 13)
eff((("Σ(36×3)", ("S108",)), ("Σ(72×3)", ("S216", "S216p")), ("Σ(216×3)", ("S648", "S648p")), ("Σ(360×3)", ("S1080", "S1080p"))), "effmass_SU3.png", ((3.55, .07), (4.78, .09)), 3, ((1, 7), (2, 9)), (1.3, 1.6), 16)
