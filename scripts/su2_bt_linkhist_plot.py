#!/usr/bin/env python3
"""Compare the PLAQUETTE (washes out) vs UNITARY-GAUGE LINK (resolves) half-trace histograms.
  usage: su2_bt_linkhist_plot.py <link.dat> <plaq.dat> <out.png> [title]
"""
import sys, re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

TWOT = [-1.0, -0.5, 0.0, 0.5, 1.0]
IMP = {0.7071: '2O', 0.809: '2I', 0.309: '2I', 0.866: 'Dic6'}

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

klink, blink, xl, dl = load(sys.argv[1])
_, _, xp, dp = load(sys.argv[2])
out = sys.argv[3]
title = sys.argv[4] if len(sys.argv) > 4 else f'κ={klink:g}, β={blink:g}'

fig, ax = plt.subplots(1, 2, figsize=(15, 6), sharey=False)
for a in (ax[0], ax[1]):
    for v in TWOT:
        a.axvline(v, color='crimson', ls='--', lw=1.5, alpha=0.75, zorder=0)
    for v in IMP:
        for s in (v, -v):
            a.axvline(s, color='gray', ls=':', lw=1.0, alpha=0.6, zorder=0)
ax[0].plot(xp, dp, '-', color='#555', lw=1.8)
ax[0].set_yscale('log'); ax[0].set_title('PLAQUETTE ½Tr (product of 4 links) — washes out to continuum')
ax[0].set_xlabel('x = ½ Re Tr U_plaq'); ax[0].set_ylabel('density [log]'); ax[0].set_xlim(-1.05, 1.05)
ax[0].grid(alpha=0.25)
ax[1].plot(xl, dl, '-', color='#1a7f37', lw=2.0)
ax[1].set_title('UNITARY-GAUGE LINK ½Tr (single link) — resolves the 2T spikes')
ax[1].set_xlabel('x = ½ Re Tr [Ω U Ω†]  (φ→VEV gauge)'); ax[1].set_ylabel('density'); ax[1].set_xlim(-1.05, 1.05)
ax[1].grid(alpha=0.25)
ymax = dl.max()
for v in TWOT:
    ax[1].text(v, ymax * 1.02, f'{v:g}', color='crimson', ha='center', fontsize=11, fontweight='bold')
ax[1].text(-0.5, ymax*0.85, '←±½ = 2T\n(order-3,6;\nabsent in Q8)', color='crimson', ha='center', fontsize=9)
for v in IMP:
    ax[1].text(v, ymax*0.03, IMP[v], color='gray', ha='center', fontsize=7, rotation=90)
    ax[1].text(-v, ymax*0.03, IMP[v], color='gray', ha='center', fontsize=7, rotation=90)
fig.suptitle(f'SU(2)→2T group-identity probe — {title}\n'
             f'2T target spikes (red) at {{−1,−½,0,½,1}} weights {{1,8,6,8,1}};  gray = impostor lines (2O/2I/Dic6)',
             fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(out, dpi=120)
print(f'wrote {out}')
