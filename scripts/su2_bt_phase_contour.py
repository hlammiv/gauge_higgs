#!/usr/bin/env python3
"""Live (beta,kappa) phase-diagram contour for SU(2)+spin-3->2T. Parses every gh_string .out under the
given dirs, extracts the map observables, and renders a multi-panel heatmap/contour (scatter when sparse,
pcolormesh/tricontour when a grid is present). Marks the per-kappa susceptibility maxima (the ridges).
  usage: su2_bt_phase_contour.py <out.png> <dir1> [dir2 ...]
"""
import sys, glob, re, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.tri import Triangulation

def parse(fn):
    t = open(fn).read()
    def g(p):
        m = re.search(p, t); return float(m.group(1)) if m else np.nan
    mk = re.search(r'kappa=([\d.]+)', t); mb = re.search(r'beta=([\d.]+)', t)
    if not (mk and mb):
        b = re.search(r'_b([\d.]+?)[._]', os.path.basename(fn)); k = re.search(r'_k([\d.]+?)_', os.path.basename(fn))
        kap = float(k.group(1)) if k else np.nan; beta = float(b.group(1)) if b else np.nan
    else:
        kap, beta = float(mk.group(1)), float(mb.group(1))
    st = 'cold' if 'cold' in fn else ('hot' if 'hot' in fn else 'na')
    return dict(k=kap, b=beta, st=st,
                chi_plaq=g(r'chi_plaq = ([\d.eE+-]+)'), plaq=g(r'avg_plaquette = ([\d.]+)'),
                Pfund=g(r'P_fund_abs = ([\d.]+)'), Llink=g(r'L_link = ([\d.]+)'),
                chi_link=g(r'chi_link = ([\d.eE+-]+)'),
                chi_plaq_2T=g(r'chi_plaq_2T = ([\d.eE+-]+)'), P2T=g(r'P_2T_abs = ([\d.]+)'))

out = sys.argv[1]; dirs = sys.argv[2:]
pts = []
for d in dirs:
    for fn in glob.glob(os.path.join(d, '**', 'g_*.out'), recursive=True) + glob.glob(os.path.join(d, 'g_*.out')):
        try:
            r = parse(fn)
            if r['k'] == r['k'] and r['b'] == r['b']: pts.append(r)
        except Exception:
            pass
# dedup on (k,b,st): keep last
seen = {}
for r in pts: seen[(r['k'], r['b'], r['st'])] = r
pts = list(seen.values())
# prefer cold branch for the heatmap (equilibration-gate handled separately); fall back to any
def pick(k, b):
    cand = [r for r in pts if r['k'] == k and r['b'] == b]
    for st in ('cold', 'na', 'hot'):
        for r in cand:
            if r['st'] == st: return r
    return cand[0] if cand else None
ks = sorted({r['k'] for r in pts}); bs = sorted({r['b'] for r in pts})
n = len(pts)

PANELS = [('chi_plaq', 'chi_plaq (SU(2) specific heat) — freezing line + beta_X ridge', 'magma'),
          ('Pfund', '|P_fund| (Z2 center) — deconfinement', 'viridis'),
          ('Llink', 'L_link (matter) — localization crossover', 'cividis'),
          ('chi_link', 'chi_link (matter susceptibility) — localization / matter transition', 'inferno')]
fig, axes = plt.subplots(2, 2, figsize=(15, 11))
# shared (beta,kappa) axes for ALL panels (grid target extent, so panels are directly comparable)
BLIM = (0.35, 2.85); KLIM = (-0.5, 16.5)
# interpolate ONLY where kappa is densely sampled (>=5 distinct kappa AND no big gap), else honest scatter.
kk = sorted(ks)
maxgap = max((kk[i+1]-kk[i] for i in range(len(kk)-1)), default=99)
dense = len(ks) >= 5 and maxgap <= 2.5
mode_note = 'INTERPOLATED (tricontour)' if dense else 'SCATTER (points only — too sparse in κ to interpolate)'
for ax, (key, title, cmap) in zip(axes.flat, PANELS):
    X, Y, Z = [], [], []
    for r in pts:
        v = r[key]
        if v == v: X.append(r['b']); Y.append(r['k']); Z.append(v)
    ax.set_xlim(*BLIM); ax.set_ylim(*KLIM)
    if not X:
        ax.text(0.5, 0.5, 'no data yet', ha='center', va='center', transform=ax.transAxes, color='0.5')
    else:
        X, Y, Z = np.array(X), np.array(Y), np.array(Z)
        if dense and len(set(zip(X, Y))) >= 6:
            try:
                tcf = ax.tricontourf(Triangulation(X, Y), Z, levels=14, cmap=cmap)
                fig.colorbar(tcf, ax=ax, fraction=0.046)
                ax.plot(X, Y, 'k.', ms=2.5, alpha=0.35)   # show the actual sampling
            except Exception:
                dense = False
        if not (dense and len(set(zip(X, Y))) >= 6):
            sc = ax.scatter(X, Y, c=Z, cmap=cmap, s=260, edgecolor='0.25', lw=0.4)
            fig.colorbar(sc, ax=ax, fraction=0.046)
        for k in sorted(set(Y)):                          # per-kappa ridge (susceptibility max)
            m = Y == k
            if m.sum() >= 3:
                bb, zz = X[m], Z[m]; i = np.argmax(zz)
                ax.plot(bb[i], k, 'w o', ms=5, mec='k', mew=0.6)
    ax.set_xlabel('beta'); ax.set_ylabel('kappa'); ax.set_title(title, fontsize=10); ax.grid(alpha=0.15)
import datetime
try: stamp = datetime.datetime.now().strftime('%H:%M')
except Exception: stamp = '?'
fig.suptitle(f'SU(2)+spin-3 -> 2T  (beta,kappa) map  |  {n} pts, {len(ks)}κ x {len(bs)}β  |  {mode_note}'
             f'  |  white o = ridge (susceptibility max) ; chi_plaq_2T (reduced-2T) deferred to the E1 pass',
             fontsize=11)
fig.tight_layout(rect=[0, 0, 1, 0.96])
fig.savefig(out, dpi=110)
print(f'wrote {out}  ({n} points, kappa={ks}, {len(bs)} betas)')
