#!/usr/bin/env python3
"""Extract the phase-diagram ridges from finished grid points: per kappa, locate
  (a) the chi_plaq freezing ridge beta_f(kappa) = argmax chi_plaq,
  (b) the L_link localization crossover = argmax |dL/dbeta|,
and flag whether the beta=0.2 spacing actually RESOLVES the chi_plaq peak (peak interior + curvature).
  usage: su2_bt_ridges.py [dir ...]"""
import sys, glob, re, os, numpy as np

dirs = sys.argv[1:] or ['su2_bt_B/phase1_grid', 'su2_bt_B/phase1_grid_local']
def g(t, p):
    m = re.search(p, t); return float(m.group(1)) if m else np.nan
rows = {}   # (k,b) -> dict, prefer cold, fall back
for d in dirs:
    for f in glob.glob(os.path.join(d, 'g_k*_b*.out')):
        t = open(f).read()
        if 'chi_plaq =' not in t: continue
        mk = re.search(r'kappa=([\d.]+)', t); mb = re.search(r'beta=([\d.]+)', t)   # header = authoritative
        if mk and mb:
            k, b = float(mk.group(1)), float(mb.group(1))
        else:
            m = re.search(r'_k([\d.]+)_b([\d.]+)_(?:cold|hot)', os.path.basename(f))  # greedy, full beta
            if not m: continue
            k, b = float(m.group(1)), float(m.group(2))
        st = 'cold' if 'cold' in f else ('hot' if 'hot' in f else 'na')
        rec = dict(chi=g(t, r'chi_plaq = ([\d.eE+-]+)'), plaq=g(t, r'avg_plaquette = ([\d.]+)'),
                   L=g(t, r'L_link = ([\d.]+)'), P=g(t, r'P_fund_abs = ([\d.]+)'))
        # prefer cold; keep it if not present yet or this is cold
        if (k, b) not in rows or st == 'cold':
            rows[(k, b)] = rec

ks = sorted({k for (k, b) in rows})
print(f"{'kappa':>5} | {'beta_f (chi_plaq peak)':>22} | {'L_link crossover':>16} | resolved?")
ridges = []
for k in ks:
    bs = sorted(b for (kk, b) in rows if kk == k)
    if len(bs) < 3:
        print(f"{k:>5g} |  only {len(bs)} beta done — need >=3"); continue
    chi = np.array([rows[(k, b)]['chi'] for b in bs])
    L = np.array([rows[(k, b)]['L'] for b in bs])
    bb = np.array(bs)
    i = int(np.nanargmax(chi)); bf = bb[i]
    # localization crossover = steepest L rise
    dL = np.gradient(L, bb); j = int(np.nanargmax(np.abs(dL))); bx = bb[j]
    # resolution: peak interior (not at an endpoint) AND neighbors below peak (a real local max)
    interior = 0 < i < len(bs) - 1
    complete = len(bs) >= 11 and bb[-1] >= 2.6      # column spans the freezing region (13 betas 0.4-2.8)
    resolved = interior and chi[i] > chi[i-1] and chi[i] > chi[i+1]
    if not complete:
        tag = f'INCOMPLETE ({len(bs)}/13 beta) -> beta_f PREMATURE'
    else:
        tag = 'RESOLVED' if resolved else ('peak@EDGE(extend beta)' if not interior else 'flat/noisy')
    span = f"[{bb[0]:.1f},{bb[-1]:.1f}] n={len(bs)}"
    print(f"{k:>5g} | beta_f={bf:>5.2f} chi={chi[i]:>6.2f} {span:>9} | beta_x={bx:>5.2f} dL={dL[j]:>5.2f} | {tag}")
    ridges.append((k, bf, chi[i], bx, resolved))

print(f"\n  {sum(r[4] for r in ridges)}/{len(ridges)} kappa-columns have a RESOLVED chi_plaq peak at beta=0.2 spacing")
print("  beta_f(kappa) should DESCEND + weaken with kappa (check-mark picture); peak@EDGE => extend beta range there")
if len(ridges) >= 2:
    print("\n  beta_f(kappa) so far:  " + "  ".join(f"k{r[0]:g}:{r[1]:.2f}(chi{r[2]:.0f})" for r in ridges))
