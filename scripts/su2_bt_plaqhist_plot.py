#!/usr/bin/env python3
"""Render plaquette half-trace histograms rho(x) as PNG, with the 2T target spikes
{-1,-1/2,0,+1/2,+1} and the impostor lines (2O +-0.707, 2I +-0.309/+-0.809, Dic6 +-0.866)
marked. Two panels: full (log-y, +1 peak dominates) + zoom on the discriminating region.

  usage: su2_bt_plaqhist_plot.py <dir> <out.png> [title]
"""
import sys, glob, os, re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

TWOT = [-1.0, -0.5, 0.0, 0.5, 1.0]
TWOT_W = {-1.0: '1/24', -0.5: '8/24', 0.0: '6/24', 0.5: '8/24', 1.0: '1/24'}
IMPOSTOR = {0.7071: '2O', 0.809: '2I', 0.309: '2I', 0.866: 'Dic6'}

def load(fn):
    x, d = [], []
    kap = beta = np.nan
    for ln in open(fn):
        if ln.startswith('#'):
            m = re.search(r'kappa=([\d.]+) beta=([\d.]+)', ln)
            if m: kap, beta = float(m.group(1)), float(m.group(2))
            continue
        p = ln.split()
        if len(p) >= 3: x.append(float(p[0])); d.append(float(p[2]))
    return kap, beta, np.array(x), np.array(d)

d = sys.argv[1]
out = sys.argv[2]
title = sys.argv[3] if len(sys.argv) > 3 else os.path.basename(d)
files = sorted(glob.glob(os.path.join(d, 'ph_*.dat')),
               key=lambda f: (float(re.search(r'_k([\d.]+)_', f).group(1)),
                              float(re.search(r'_b([\d.]+?)\.dat', f).group(1))))
data = [load(f) for f in files]
data = [t for t in data if len(t[2]) > 10]
if not data:
    print('no histograms'); sys.exit(0)
# one representative beta per kappa (the lowest = closest to freeze, most spread)
bykap = {}
for kap, beta, x, dd in data:
    if kap not in bykap or beta < bykap[kap][1]:
        bykap[kap] = (kap, beta, x, dd)
series = sorted(bykap.values())

fig, ax = plt.subplots(1, 2, figsize=(15, 6))
cmap = plt.cm.viridis(np.linspace(0.15, 0.9, len(series)))
for (kap, beta, x, dd), c in zip(series, cmap):
    ax[0].plot(x, dd, '-', color=c, lw=1.5, label=f'κ={kap:g}, β={beta:g}')
    ax[1].plot(x, dd, '-', color=c, lw=1.6, label=f'κ={kap:g}, β={beta:g}')
for a in ax:
    for v in TWOT:
        a.axvline(v, color='crimson', ls='--', lw=1.4, alpha=0.7, zorder=0)
    for v, nm in IMPOSTOR.items():
        for s in (v, -v):
            a.axvline(s, color='gray', ls=':', lw=1.0, alpha=0.6, zorder=0)
# annotate 2T target lines (top)
for v in TWOT:
    ax[1].text(v, ax[1].get_ylim()[1] if False else 0, '', )
ax[0].set_yscale('log')
ax[0].set_title('full distribution (log-y) — red dashed = 2T {−1,−½,0,½,1}; gray dotted = impostor lines')
ax[0].set_xlabel('x = ½ Re Tr U_plaq'); ax[0].set_ylabel('density ρ(x)  [log]')
ax[0].set_xlim(-1.05, 1.05); ax[0].legend(fontsize=8, loc='upper left'); ax[0].grid(alpha=0.25)
# zoom panel: discriminating region, cap y to see the ±½ / 0 / −1 structure (not the +1 peak)
ax[1].set_xlim(-1.05, 0.72)
ymax = 0
for _, _, x, dd in series:
    m = x < 0.72
    ymax = max(ymax, dd[m].max())
ax[1].set_ylim(0, ymax * 1.15)
ax[1].set_title('ZOOM on the discriminating region — is there a BUMP at ±½ (2T) or smooth (continuum/Q8)?')
ax[1].set_xlabel('x = ½ Re Tr U_plaq'); ax[1].set_ylabel('density ρ(x)')
ax[1].grid(alpha=0.25); ax[1].legend(fontsize=8, loc='upper left')
# label the key lines on the zoom
for v in [-1, -0.5, 0, 0.5]:
    ax[1].text(v, ymax * 1.08, f'{v:g}', color='crimson', ha='center', fontsize=9, fontweight='bold')
for v, nm in [(-0.866, 'Dic6'), (-0.809, '2I'), (-0.707, '2O'), (-0.309, '2I'), (0.707, '2O')]:
    if v > -1.05 and v < 0.72:
        ax[1].text(v, ymax * 0.02, nm, color='gray', ha='center', fontsize=7, rotation=90)
fig.suptitle(f'{title}\nSU(2)→2T plaquette ½-trace histogram (group-identity probe): 2T target = spikes at red lines, weights {{1,8,6,8,1}}',
             fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.95])
fig.savefig(out, dpi=120)
print(f'wrote {out}  ({len(series)} kappa curves)')
