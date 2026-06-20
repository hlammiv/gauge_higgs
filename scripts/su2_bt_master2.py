#!/usr/bin/env python3
"""bt_master v2 -- built from the GH_GUPD grid (su2_bt_B/grid/g_L{L}_k{k}_b{b}_{hot,cold}.out) with the
CORRECT observable per boundary (per docs/su2_bt_master_protocol.md, 3 phases GIVEN by the endpoints):

  Boundary #1 (confined <-> weak-coupling / deconfinement) = sigma_fund KNEE (crosses ~0.3) AND/OR the
      Polyakov |P_fund| rise. Crossover at low kappa -> hot~cold. ~kappa-independent ~2.2, -> 2.24 at kappa->inf.
  Boundary #2 (-> Higgs, hard-separated) = the FREEZING: chi_plaq PEAK in beta (+ plaquette jump). First-order
      -> hot/cold may differ; report the chi_plaq peak per start, the pair brackets the line.

This DOES NOT use the window-ambiguous LLR beta_f for the boundary (the k4 vs k6 basins showed it conflates
freezing with deconfinement). 3 phases is the fixed framework; we MEASURE the two line shapes + triple region.

  usage: su2_bt_master2.py [L=4] [grid_dir=su2_bt_B/grid]
"""
import sys, glob, re, os, collections
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

L   = int(sys.argv[1]) if len(sys.argv) > 1 else 4
d   = sys.argv[2] if len(sys.argv) > 2 else 'su2_bt_B/grid'

def grabf(t, pat):
    m = re.search(pat, t); return float(m.group(1)) if m else np.nan

# (kappa,start) -> {beta: dict(obs)}
data = collections.defaultdict(dict)
for f in sorted(glob.glob(os.path.join(d, f'g_L{L}_k*_b*_*.out'))):
    m = re.search(rf'g_L{L}_k([\d.]+)_b([\d.]+)_(hot|cold)', os.path.basename(f))
    if not m: continue
    k, b, st = float(m.group(1)), float(m.group(2)), m.group(3)
    t = open(f).read()
    if 'sigma_fund' not in t: continue
    data[(k, st)][b] = dict(
        sig = grabf(t, r'sigma_fund.*?=\s*([\d.]+)'),
        cp  = grabf(t, r'chi_plaq = ([\d.eE+-]+)'),
        pl  = grabf(t, r'avg_plaquette = ([\d.]+)'),
        P   = grabf(t, r'P_fund_abs = ([\d.]+)'),
    )

kappas = sorted({k for (k, s) in data})
def series(k, st, key):
    dd = data.get((k, st), {}); bs = np.array(sorted(dd))
    return bs, np.array([dd[b][key] for b in bs])

def knee(k, st, thr=0.30):                      # boundary #1: beta where sigma_fund crosses thr (interp)
    bs, sg = series(k, st, 'sig')
    if len(bs) < 2 or np.nanmin(sg) > thr or np.nanmax(sg) < thr: return np.nan
    for i in range(len(bs)-1):                   # first downward crossing
        if sg[i] >= thr >= sg[i+1]:
            return bs[i] + (bs[i+1]-bs[i])*(sg[i]-thr)/(sg[i]-sg[i+1])
    return np.nan

def cp_peak(k, st):                              # boundary #2: beta of chi_plaq peak (quad-refined)
    bs, cp = series(k, st, 'cp')
    if len(bs) < 3 or np.all(np.isnan(cp)): return np.nan, np.nan
    i = int(np.nanargmax(cp))
    if 0 < i < len(bs)-1:
        y0,y1,y2 = cp[i-1:i+2]; den=(y0-2*y1+y2)
        bp = bs[i]-0.5*(bs[i+1]-bs[i])*(y2-y0)/den if abs(den)>1e-9 else bs[i]
    else: bp = bs[i]
    return bp, cp[i]

print(f'=== bt_master v2 inputs (L={L}) ===')
print(f'{"k":>5} {"knee_hot":>9} {"knee_cold":>10} {"cp_peak_hot":>12} {"cp_peak_cold":>13}  (chi_plaq_max)')
b1, b2 = {}, {}
for k in kappas:
    kh, kc = knee(k,'hot'), knee(k,'cold')
    ph, vph = cp_peak(k,'hot'); pc, vpc = cp_peak(k,'cold')
    b1[k] = np.nanmean([kh,kc])
    b2[k] = (ph, pc)
    f=lambda x:f'{x:.3f}' if x==x else '  --'
    print(f'{k:>5} {f(kh):>9} {f(kc):>10} {f(ph):>12} {f(pc):>13}  ({np.nanmax([vph,vpc]):.0f})')

# ---- plot ----
fig, ax = plt.subplots(figsize=(7.5, 6))
k1 = sorted(k for k in kappas if b1[k]==b1[k])
if k1: ax.plot([b1[k] for k in k1], k1, 'o-', color='C0', label='#1 deconfinement ($\\sigma_{fund}$ knee)')
# freezing: plot hot & cold cp-peaks, shade between
kf = sorted(k for k in kappas if (b2[k][0]==b2[k][0] or b2[k][1]==b2[k][1]))
for k in kf:
    ph, pc = b2[k]
    if ph==ph: ax.plot(ph, k, 's', color='C3', ms=5)
    if pc==pc: ax.plot(pc, k, 'D', color='C1', ms=5, mfc='none')
    if ph==ph and pc==pc: ax.plot([min(ph,pc),max(ph,pc)],[k,k], '-', color='C3', alpha=0.3, lw=4)
ax.plot([], [], 's', color='C3', label='#2 freezing ($\\chi_{plaq}$ peak, hot)')
ax.plot([], [], 'D', color='C1', mfc='none', label='#2 freezing ($\\chi_{plaq}$ peak, cold)')
ax.axvline(2.24, color='gray', ls=':', label='pure-2T $\\beta$=2.24 ($\\kappa\\to\\infty$ anchor)')
ax.set_xlabel('$\\beta$'); ax.set_ylabel('$\\kappa$')
ax.set_title(f'SU(2)$\\to$2T bt_master v2 (L={L}, GH_GUPD grid)\n#1 $\\sigma_{{fund}}$ knee, #2 $\\chi_{{plaq}}$ peak (hot/cold bracket); 3 phases GIVEN')
ax.set_xlim(1.5, 3.0); ax.legend(fontsize=8, loc='upper left'); ax.grid(alpha=0.3)
out = f'su2_bt_master2_L{L}.png'
fig.tight_layout(); fig.savefig(out, dpi=120)
print(f'\nwrote {out}  ({len(kappas)} kappa with data)')
