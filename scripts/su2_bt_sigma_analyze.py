#!/usr/bin/env python3
"""sigma_fund(beta,kappa) ORDER-PARAMETER map for the SU(2)->2T 3-gauge-phase diagram.

The fundamental string tension sigma_fund (gh_string Creutz plateau) is the gauge-defined order parameter
for ALL three phases (spin-3 is center-blind -> unscreenable fundamental):
   CONFINED  sigma_fund ~ 0.5      |  WEAK-COUPLING  sigma_fund ~ 0.1      |  FROZEN-2T  sigma_fund ~ 0.
Reads su2_bt_B/ghs_L8_*.out (+ ghs_L8cold_*.out -- PREFERRED at high kappa, where the hot start traps on a
metastable confined branch). Plots sigma_fund over (beta,kappa) and extracts the two data-driven boundaries:
  #1 bulk crossover  = the steep sigma_fund knee (confined -> weak-coupling), per kappa.
  #2 freezing        = sigma_fund collapse to the floor (weak-coupling -> frozen-2T), per kappa.
Also dumps the L8<->L12 sigma_fund FSS where both exist (is the weak-coupling tier L-stable, not an L-floor?).

  usage: su2_bt_sigma_analyze.py [--plot]
"""
import glob, re, sys, numpy as np
from collections import defaultdict

def grabf(t, key):
    m = re.search(rf'{re.escape(key)}\s*=\s*([-\d.eE+]+)', t); return float(m.group(1)) if m else np.nan

def sigma_of(t):
    m = re.search(r'sigma_fund = ([0-9.]+)', t)
    if m: return float(m.group(1)), False
    m = re.search(r'sigma_fund:\s*only chi\(2,2\)[^=]*= ([0-9.]+)', t)   # only-chi22 fallback (upper bound)
    if m: return float(m.group(1)), True
    m = re.search(r'chi\(2,2\) = ([0-9.]+)', t)
    if m: return float(m.group(1)), True
    return np.nan, True

def load(L):
    """Return {(beta,kappa): dict}. For each (b,k) prefer the COLD-start file (equilibrium frozen branch)."""
    d = {}
    files = sorted(glob.glob(f'su2_bt_B/ghs_L{L}_b*_k*.out')) + sorted(glob.glob(f'su2_bt_B/ghs_L{L}cold_b*_k*.out'))
    for f in files:
        m = re.search(r'_b([0-9.]+)_k([0-9.]+)\.out$', f)
        if not m: continue
        b, k = float(m.group(1)), float(m.group(2))
        t = open(f).read()
        sig, isupper = sigma_of(t)
        if np.isnan(sig): continue
        cold = 'cold' in f
        rec = dict(sigma=sig, upper=isupper, chi_plaq=grabf(t, 'chi_plaq'),
                   plaq=grabf(t, 'avg_plaquette'), Pabs=grabf(t, 'P_fund_abs'), cold=cold)
        if (b, k) not in d or (cold and not d[(b, k)]['cold']):   # cold overrides hot
            d[(b, k)] = rec
    return d

L8 = load(8); L12 = load(12)
print(f'loaded L8: {len(L8)} points, L12: {len(L12)} points')

# ---- per-kappa profiles + boundary extraction ----
FLOOR = 0.03      # sigma_fund <= FLOOR -> frozen-2T / deconfined floor
KNEE  = 0.30      # the bulk crossover: sigma_fund crosses ~half of the confined value (~0.5)
byk = defaultdict(list)
for (b, k), r in L8.items(): byk[k].append((b, r['sigma'], r['plaq'], r['cold']))
print('\nkappa | sigma_fund(beta) [* = cold]            | #1 bulk-crossover beta(sig~0.3) | #2 freezing beta(sig<0.03)')
b1 = {}; b2 = {}
for k in sorted(byk):
    pts = sorted(byk[k])
    prof = ' '.join(f'{b:.2f}:{s:.3f}{"*" if c else ""}' for b, s, p, c in pts)
    bs = np.array([b for b, s, p, c in pts]); ss = np.array([s for b, s, p, c in pts])
    # #1: linear-interp beta where sigma crosses KNEE on the way down
    bx = np.nan
    for i in range(len(bs) - 1):
        if ss[i] >= KNEE > ss[i + 1]:
            bx = bs[i] + (KNEE - ss[i]) / (ss[i + 1] - ss[i]) * (bs[i + 1] - bs[i]); break
    # #2: lowest beta where sigma drops below FLOOR (frozen)
    bf = next((b for b, s, p, c in pts if s <= FLOOR), np.nan)
    if np.isfinite(bx): b1[k] = bx
    if np.isfinite(bf): b2[k] = bf
    print(f'  {k:<4} | {prof[:60]:<60} | {bx if np.isfinite(bx) else float("nan"):>6.2f}                          | {bf if np.isfinite(bf) else float("nan"):>6.2f}')

# ---- L8 <-> L12 FSS (weak-coupling tier real, or an L-floor?) ----
common = sorted(set(L8) & set(L12))
if common:
    print('\nL8<->L12 sigma_fund FSS (weak-coupling/floor points):')
    for (b, k) in common:
        s8, s12 = L8[(b, k)]['sigma'], L12[(b, k)]['sigma']
        tag = 'L-STABLE' if abs(s12 - s8) < 0.02 + 0.1*s8 else 'L-DROP' if s12 < s8 else 'L-RISE'
        print(f'  b{b} k{k}: L8={s8:.3f} L12={s12:.3f}  {tag}')

if '--plot' in sys.argv:
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(9, 6.5))
    bs = np.array([b for b, k in L8]); ks = np.array([k for b, k in L8])
    sg = np.array([max(L8[(b, k)]['sigma'], 1e-4) for b, k in L8])
    sc = ax.scatter(bs, ks, c=np.log10(sg), s=140, cmap='viridis', edgecolor='k', lw=0.4, zorder=3)
    cb = plt.colorbar(sc, ax=ax); cb.set_label(r'$\log_{10}\,\sigma_{fund}$ (string tension)')
    for (b, k) in L8:
        ax.annotate(f'{L8[(b,k)]["sigma"]:.2f}', (b, k), fontsize=6, ha='center', va='center', color='white')
    if b1: o = sorted(b1.items()); ax.plot([v for k, v in o], [k for k, v in o], 's--', color='lime', ms=7, lw=1.5, label='#1 bulk crossover ($\\sigma_{fund}{\\approx}0.3$)')
    if b2: o = sorted(b2.items()); ax.plot([v for k, v in o], [k for k, v in o], 'o-', color='red', ms=7, lw=2, label='#2 freezing ($\\sigma_{fund}{<}0.03$)')
    ax.set_yscale('log'); ax.set_xlabel(r'$\beta$'); ax.set_ylabel(r'$\kappa$ (log)')
    ax.set_title(r'SU(2)$\to$2T: $\sigma_{fund}$ order parameter (DATA) — 3 tiers = 3 phases')
    ax.legend(fontsize=9); ax.grid(alpha=0.3, which='both')
    plt.tight_layout(); plt.savefig('su2_bt_sigma_map.png', dpi=130); print('\nwrote su2_bt_sigma_map.png')
