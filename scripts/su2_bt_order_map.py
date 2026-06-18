#!/usr/bin/env python3
"""First-order-vs-crossover ORDER MAP for SU(2)->2T gauge freezing at L=8, from EXISTING canonical
(non-LLR) data only -- so beta_f is only ever located where a transition exists. Reads su2_bt_B/B_L8_*.out
(hot) + su2_bt_B/B_L8cold_*.out (cold), extracts chi_plaq(beta), plaquette jump, tau_int(L_link), and the
hot/cold hysteresis gap per kappa, and classifies each kappa. Pure analysis, no MC.
  usage: su2_bt_order_map.py [--plot]"""
import glob, re, sys, numpy as np
from collections import defaultdict

def parse(fn):
    t = open(fn).read()
    g = lambda pat: (re.search(pat, t) or [None, None])[1]
    b = re.search(r'beta=([\d.]+)', t); k = re.search(r'kappa=([\d.]+)', t)
    pl = re.search(r'plaquette\s*=\s*([\d.eE+-]+)\s*\+/-\s*([\d.eE+-]+)\s+chi_plaq=([\d.eE+-]+)', t)
    ll = re.search(r'L_link\s*=\s*([\d.eE+-]+)\s*\+/-\s*([\d.eE+-]+)\s+chi_link=([\d.eE+-]+)', t)
    ta = re.search(r'tau_int\(L_link\)=([\d.eE+-]+)', t)
    if not (b and k and pl): return None
    return dict(beta=float(b[1]), kappa=float(k[1]), plaq=float(pl[1]), plaq_err=float(pl[2]),
               chi_plaq=float(pl[3]), L_link=float(ll[1]) if ll else np.nan,
               chi_link=float(ll[3]) if ll else np.nan, tau=float(ta[1]) if ta else np.nan)

hot = defaultdict(list); cold = defaultdict(list)
for fn in glob.glob('su2_bt_B/B_L8_b*_k*.out'):
    r = parse(fn)
    if r: hot[r['kappa']].append(r)
for fn in glob.glob('su2_bt_B/B_L8cold_b*_k*.out'):
    r = parse(fn)
    if r: cold[r['kappa']].append(r)

rows = []
for k in sorted(hot):
    H = sorted(hot[k], key=lambda r: r['beta'])
    betas = np.array([r['beta'] for r in H]); chi = np.array([r['chi_plaq'] for r in H])
    plaq = np.array([r['plaq'] for r in H]); perr = np.array([r['plaq_err'] for r in H])
    tau = np.array([r['tau'] for r in H])
    ip = int(np.argmax(chi)); chi_pk = chi[ip]; b_pk = betas[ip]
    # plaquette jump between adjacent betas (transition-region only, beta>=2.0)
    msk = betas >= 2.0
    jump = float(np.max(np.abs(np.diff(plaq[msk])))) if msk.sum() > 1 else 0.0
    tau_mx = float(np.nanmax(tau)) if tau.size else np.nan
    err_infl = float(np.nanmax(perr[msk]) / np.nanmin(perr)) if msk.sum() and np.nanmin(perr) > 0 else np.nan
    # hysteresis: max |hot_plaq - cold_plaq| at matching beta
    hyst = np.nan
    if k in cold:
        C = {round(r['beta'], 3): r['plaq'] for r in cold[k]}
        diffs = [abs(r['plaq'] - C[round(r['beta'], 3)]) for r in H if round(r['beta'], 3) in C]
        if diffs: hyst = float(max(diffs))
    # classify. Hysteresis (cold vs hot) is the cleanest discriminator where cold data exists; the
    # chi_plaq peak confirms it but can be UNRESOLVED if the beta grid skipped the (kappa-dependent)
    # transition beta -> flag that as grid-gapped rather than calling it a clean locate-able point.
    first = chi_pk > 5 or (not np.isnan(hyst) and hyst > 0.05) or jump > 0.20
    if first and chi_pk > 5:
        cls = 'FIRST-ORDER'
    elif first:
        cls = 'FIRST-ORDER (chi-pk UNRESOLVED: grid-gapped)'
    elif chi_pk < 1.5:
        cls = 'crossover'
    else:
        cls = 'borderline'
    # grid adequacy: need a few betas spanning the peak in the transition region
    ng = int(msk.sum())
    if 'grid' not in cls and ng < 4: cls += ' (grid-thin)'
    rows.append(dict(kappa=k, b_pk=b_pk, chi_pk=chi_pk, jump=jump, tau_mx=tau_mx, err_infl=err_infl,
                     hyst=hyst, nbeta=len(betas), ngrid_tr=ng, cls=cls))

# report
print(f"{'kappa':>6} {'b_peak':>7} {'chi_pk':>9} {'plaq_jump':>10} {'tau_max':>8} {'err_infl':>9} "
      f"{'hyst':>7} {'nbeta':>6} {'class':<22}")
for r in rows:
    print(f"{r['kappa']:>6.1f} {r['b_pk']:>7.2f} {r['chi_pk']:>9.2f} {r['jump']:>10.3f} "
          f"{r['tau_mx']:>8.1f} {r['err_infl']:>9.1f} "
          f"{(r['hyst'] if not np.isnan(r['hyst']) else -1):>7.3f} {r['nbeta']:>6d} {r['cls']:<22}")

fo = [r['kappa'] for r in rows if r['cls'].startswith('FIRST')]
xo = [r['kappa'] for r in rows if r['cls'].startswith('cross')]
print(f"\nFIRST-ORDER kappa: {fo}")
print(f"CROSSOVER kappa:   {xo}")
if fo and xo:
    print(f"crossover->first-order endpoint kappa* in ({max(xo)}, {min(fo)}]")
safe = [r['kappa'] for r in rows if r['cls'] == 'FIRST-ORDER' and r['ngrid_tr'] >= 4]
print(f"SAFE to locate beta_f (clean 1st-order + adequate grid): {safe}")

if '--plot' in sys.argv:
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    ks = [r['kappa'] for r in rows]; cp = [r['chi_pk'] for r in rows]
    fig, ax = plt.subplots(figsize=(7.5, 5))
    ax.semilogy(ks, cp, 'o-', color='darkred')
    ax.axhline(5, ls='--', color='gray', alpha=.7, label='1st-order threshold (chi_pk>5)')
    for r in rows: ax.annotate(r['cls'].split()[0], (r['kappa'], r['chi_pk']), fontsize=7,
                               textcoords='offset points', xytext=(4, 4))
    ax.set_xlabel('kappa'); ax.set_ylabel('chi_plaq peak height (L=8)')
    ax.set_title('SU(2)->2T gauge freezing: order map (chi_plaq peak vs kappa)')
    ax.legend(); ax.grid(alpha=.3, which='both')
    plt.tight_layout(); plt.savefig('su2_bt_B/order_map_L8.png', dpi=130); print('wrote su2_bt_B/order_map_L8.png')
