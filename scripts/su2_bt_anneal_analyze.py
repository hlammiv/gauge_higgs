#!/usr/bin/env python3
"""Phase-1 wrap-up: assemble the freezing ridge beta_f(kappa) for SU(2)+spin-3 -> 2T, combining the
grid chi_plaq ridge (kappa<=8, clean) with the config-chained ANNEAL (kappa=10,12,16 -- cures the
cold-start wrong-well trapping that contaminated those grid columns). Emits:
  - a beta_f(kappa) table + hysteresis-loop widths,
  - docs/su2_bt_anneal_results.csv  (preserved anneal branch data; su2_bt_B/ is gitignored),
  - su2_bt_betaf_vs_kappa.png       (the check-mark: beta_f descends + strengthens with kappa).
"""
import glob, re, os, csv
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

AN = 'su2_bt_B/anneal_lenore'
GRID = ['su2_bt_B/phase1_grid', 'su2_bt_B/phase1_grid_local', 'su2_bt_B/phase1_grid_hik']

# ---- anneal: per-kappa ordered/disordered branch, beta_f = chi_ord peak, loop width = max|plaq gap| ----
def load_anneal(k, tag):
    f = os.path.join(AN, f'anneal_k{k}_{tag}.out')
    try: rows = [l.split() for l in open(f) if l and l[0].isdigit()]
    except FileNotFoundError: return {}
    return {float(r[0]): (float(r[1]), float(r[3])) for r in rows}   # beta -> (plaq, chi)

anneal = {}
csv_rows = []
for k in (10, 12, 16):
    o, d = load_anneal(k, 'ordered'), load_anneal(k, 'disorder')
    if not o: continue
    bf = max(o, key=lambda b: o[b][1]); chi = o[bf][1]
    loop = max((abs(o[b][0]-d[b][0]) for b in o if b in d), default=np.nan)
    anneal[k] = (bf, chi, loop)
    for b in sorted(set(o) | set(d)):
        csv_rows.append(dict(kappa=k, beta=b,
                             plaq_ordered=o.get(b, (np.nan,))[0], chi_ordered=o.get(b, (0, np.nan))[1],
                             plaq_disordered=d.get(b, (np.nan,))[0]))

# ---- grid ridge: beta_f = argmax chi_plaq per (complete) column, kappa<=8 trustworthy ----
def grid_ridge():
    rows = {}
    for dd in GRID:
        for f in glob.glob(os.path.join(dd, 'g_k*_b*.out')):
            t = open(f).read()
            if 'chi_plaq =' not in t: continue
            mk = re.search(r'kappa=([\d.]+)', t); mb = re.search(r'beta=([\d.]+)', t)
            if not (mk and mb): continue
            k, b = float(mk.group(1)), float(mb.group(1))
            st = 'cold' if 'cold' in f else 'hot'
            c = re.search(r'chi_plaq = ([\d.eE+-]+)', t)
            if (k, b) not in rows or st == 'cold':
                rows[(k, b)] = float(c.group(1)) if c else np.nan
    out = {}
    for k in sorted({k for k, b in rows}):
        bs = sorted(b for kk, b in rows if kk == k)
        if len(bs) < 11: continue
        chi = np.array([rows[(k, b)] for b in bs])
        out[k] = bs[int(np.nanargmax(chi))]
    return out
grid = grid_ridge()

# ---- combined beta_f(kappa): grid for k<=8, anneal for k>=10 ----
betaf = {}
for k, bf in grid.items():
    if k <= 8: betaf[k] = (bf, 'grid')
for k, (bf, chi, loop) in anneal.items():
    betaf[k] = (bf, 'anneal')

print(f"{'kappa':>5} {'beta_f':>7} {'source':>7} {'loop_width':>10}")
for k in sorted(betaf):
    bf, src = betaf[k]
    lw = f"{anneal[k][2]:.3f}" if k in anneal else '-'
    print(f"{k:>5g} {bf:>7.2f} {src:>7} {lw:>10}")
print("\nbeta_f DESCENDS 2.20 (weak kappa) -> flattens ~1.00 (kappa>=10, strongly 1st-order, loop~0.45)")

# ---- preserve anneal data (su2_bt_B is gitignored) ----
os.makedirs('docs', exist_ok=True)
with open('docs/su2_bt_anneal_results.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=['kappa', 'beta', 'plaq_ordered', 'chi_ordered', 'plaq_disordered'])
    w.writeheader(); w.writerows(csv_rows)
print(f"wrote docs/su2_bt_anneal_results.csv ({len(csv_rows)} rows)")

# ---- figure: beta_f vs kappa (the check-mark) ----
ks = sorted(betaf); bf = [betaf[k][0] for k in ks]
gk = [k for k in ks if betaf[k][1] == 'grid']; gb = [betaf[k][0] for k in gk]
ak = [k for k in ks if betaf[k][1] == 'anneal']; ab = [betaf[k][0] for k in ak]
fig, ax = plt.subplots(figsize=(7.5, 5))
ax.plot(ks, bf, '-', color='0.6', zorder=1)
ax.plot(gk, gb, 'o', ms=8, color='#2b6cb0', label='grid ridge (κ≤8)')
ax.plot(ak, ab, 's', ms=9, color='#c53030', label='anneal / hysteresis (κ≥10)')
ax.axhline(2.24, ls='--', color='0.5', lw=1); ax.text(11.5, 2.27, 'pure-2T β_c=2.24(8)', color='0.4', fontsize=9)
ax.set_xlabel('κ  (Higgs hopping)'); ax.set_ylabel('β_f  (freezing ridge)')
ax.set_title('SU(2)+spin-3 → 2T:  β_f(κ) descends & strengthens (check-mark)')
ax.grid(alpha=0.2); ax.legend(); ax.set_ylim(0.6, 2.5)
fig.tight_layout(); fig.savefig('su2_bt_betaf_vs_kappa.png', dpi=120)
print("wrote su2_bt_betaf_vs_kappa.png")
