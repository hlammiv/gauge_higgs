#!/usr/bin/env python3
"""bt_master v3 -- the PROVEN-tools phase diagram (per docs/su2_bt_weakhiggs_observable_path.md).
m_V and spin-3 V(R)-screening are DEAD ENDS (both phases massive; spin-3 loop Casimir-crushed). The real
observables, all emitted by the GH_GUPD gh_string grid (su2_bt_B/grid/g_L{L}_k{k}_b{b}_{hot,cold}.out):

  Boundary #1 (confined <-> weak/deconfined) = sigma_fund KNEE (crosses ~0.3) / Polyakov; ~flat ~2.2 -> 2.24.
  Boundary #2 (-> Higgs) = the FREEZING beta_f, located by the hot-cold PLAQUETTE HYSTERESIS window
      (coexistence gap plaq_cold-plaq_hot > THR): beta_f = window midpoint. 1st-order for kappa >= kappa*.
  kappa < kappa*  : NO hysteresis -> CROSSOVER (FS-connected weak/Higgs), certified by chi_link FSS (no growth).
  Anchor: pure-2T beta_f -> 2.24 at kappa -> inf (extrapolation only).

  usage: su2_bt_master3.py [L=6]
"""
import sys, glob, re, os
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

L = int(sys.argv[1]) if len(sys.argv) > 1 else 6
GAP_THR = 0.05            # coexistence: |plaq_cold - plaq_hot| above this = hysteresis (1st-order)
KNEE = 0.30               # sigma_fund knee level (deconfinement)

def grab(t, pat):
    m = re.search(pat, t); return float(m.group(1)) if m else np.nan

def series(kstr, st, key):                                       # kstr = the filename kappa token, e.g. '4','3.5'
    d = {}
    for f in glob.glob(f'su2_bt_B/grid/g_L{L}_k{kstr}_b*_{st}.out'):
        t = open(f).read()
        if 'sigma_fund' not in t: continue
        b = float(re.search(r'_b([\d.]+)_', f).group(1))
        pat = {'pl': r'avg_plaquette = ([\d.]+)', 'sig': r'sigma_fund\s*=\s*([\d.]+)',
               'cl': r'chi_link = ([\d.eE+-]+)', 'P': r'P_fund_abs = ([\d.]+)'}[key]
        d[b] = grab(t, pat)
    return d

# kappa tokens exactly as they appear in filenames (avoid 4 vs 4.0 mismatch)
ktoks = sorted({re.search(r'_k([\d.]+)_b', f).group(1)
                for f in glob.glob(f'su2_bt_B/grid/g_L{L}_k*_b*_hot.out')}, key=float)
kappas = [float(t) for t in ktoks]

b1, b2, xover = {}, {}, []
print(f'{"k":>5} {"deconf(knee)":>13} {"freeze beta_f":>14} {"hyst window":>16} {"chi_link_max":>13}')
for kt in ktoks:
    k = float(kt)
    sg = series(kt, 'hot', 'sig')                                 # boundary #1: sigma_fund knee (hot)
    knee = np.nan
    if sg:
        bs = np.array(sorted(sg)); sv = np.array([sg[b] for b in bs])
        for i in range(len(bs)-1):
            if sv[i] >= KNEE >= sv[i+1]:
                knee = bs[i] + (bs[i+1]-bs[i])*(sv[i]-KNEE)/(sv[i]-sv[i+1]); break
    b1[k] = knee
    # boundary #2: hot-cold plaq hysteresis window
    ph, pc = series(kt, 'hot', 'pl'), series(kt, 'cold', 'pl')
    win = sorted(b for b in (set(ph) & set(pc)) if pc[b]-ph[b] > GAP_THR)
    bf = (min(win)+max(win))/2 if win else np.nan
    b2[k] = bf
    clmax = max(series(kt, 'hot', 'cl').values()) if series(kt, 'hot', 'cl') else np.nan
    if not win and not np.isnan(clmax):
        xover.append(k)
    ws = f'[{min(win):.2f},{max(win):.2f}]' if win else 'none(xover?)'
    f = lambda x: f'{x:.3f}' if x == x else '   --'
    print(f'{k:>5} {f(knee):>13} {f(bf):>14} {ws:>16} {clmax:>13.2f}')

# ---- plot ----
fig, ax = plt.subplots(figsize=(7.5, 6))
k1 = sorted(k for k in kappas if b1[k] == b1[k])
if k1: ax.plot([b1[k] for k in k1], k1, 'o-', color='C0', lw=1.5, label='#1 deconfinement ($\\sigma_{fund}$ knee)')
k2 = sorted(k for k in kappas if b2[k] == b2[k])
if k2: ax.plot([b2[k] for k in k2], k2, 's-', color='C3', lw=1.5, label='#2 freezing $\\beta_f$ (plaq hysteresis)')
ax.axvline(2.24, color='gray', ls=':', label='pure-2T 2.24 ($\\kappa\\to\\infty$)')
if xover:
    ax.axhspan(min(xover)-0.05, max(xover)+0.05, color='gold', alpha=0.12,
               label=f'crossover (no hyst): $\\kappa\\in${[round(x,1) for x in xover]}')
ax.set_xlabel('$\\beta$'); ax.set_ylabel('$\\kappa$')
ax.set_xlim(1.5, 3.0)
ax.set_title(f'SU(2)$\\to$2T bt_master v3 (L={L}): proven observables\n#1 $\\sigma_{{fund}}$ knee, #2 freezing hysteresis $\\beta_f$; weak$\\leftrightarrow$Higgs sharp only for $\\kappa\\gtrsim\\kappa^*$')
ax.legend(fontsize=8, loc='upper left'); ax.grid(alpha=0.3)
out = f'su2_bt_master3_L{L}.png'
fig.tight_layout(); fig.savefig(out, dpi=120)
print(f'\nwrote {out}   (triple = where #1 knee meets #2 freeze; crossover kappas: {[round(x,1) for x in xover]})')
