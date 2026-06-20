#!/usr/bin/env python3
"""Decisive 2D test: does the joint rho(A,B) sampler at fixed b0 (a) reconstruct beta_f(L4,k6)=1.91 via the
a1(e) equal-area, and (b) HOLD the matter box (resid_b << hwB) -- the test the U(1) E2 axis FAILED?

2D columns: e0 A0 b0 B0 a1 a2 acc_matter resid_e resid_b meanE meanB plaq side
  -> a1 = gauge slope dlnrho/dA at fixed B (equal-area -> beta_f); resid_b = matter-box residual.

  usage: su2_llr_2d_validate.py [llr2d_out] [beta_f_1DA=1.91]
"""
import sys, numpy as np
sys.path.insert(0, 'scripts')
from su2_llr_betaf import beta_f

fn  = sys.argv[1] if len(sys.argv) > 1 else 'su2_bt_B/llr2d_L4_k6_b0.75.out'
bf0 = float(sys.argv[2]) if len(sys.argv) > 2 else 1.91
NPLAQ = 1536

best = {}                                          # e0 -> (resid_e, A, a1, a2, resid_b, plaq)
residb_all, a2_all = [], []
for ln in open(fn):
    if ln.startswith('#') or not ln.strip():
        continue
    p = ln.split()
    if len(p) < 13:
        continue
    try:
        e, A, a1, a2, re, rb, pl = (float(p[0]), float(p[1]), float(p[4]),
                                    float(p[5]), float(p[7]), float(p[8]), float(p[11]))
    except ValueError:
        continue
    residb_all.append(rb); a2_all.append(a2)
    key = round(e, 5)
    if key not in best or re < best[key][0]:
        best[key] = (re, A, a1, a2, rb, pl)

e = np.array(sorted(best))
A = np.array([best[k][1] for k in e]); a1 = np.array([best[k][2] for k in e])
bf, _, A1, A2 = beta_f(A, a1)

print(f'=== 2D joint rho(A,B) decisive test: {fn} ===\n')
print('  e     plaq    a1      a2      resid_b')
for k in e:
    re_, AA, aa1, aa2, rb, pl = best[k]
    print(f'  {k:.3f}  {1-k:.3f}  {aa1:.3f}  {aa2:.3f}  {rb:.4f}')

print()
print(f'(a) A-MARGINAL beta_f:')
if bf is not None:
    print(f'    beta_f(2D) = {bf:.3f}   vs   1D-A beta_f(L4,k6) = {bf0:.2f}   ->   |dbeta| = {abs(bf-bf0):.3f}')
    print(f'    coexist basins plaq = [{1-A1/NPLAQ:.3f}, {1-A2/NPLAQ:.3f}]')
    vA = 'PASS' if abs(bf - bf0) < 0.10 else ('MARGINAL' if abs(bf - bf0) < 0.25 else 'FAIL')
    print(f'    => (a) {vA}  (back-bend reproduces 1D-A beta_f within {abs(bf-bf0):.2f})')
else:
    print('    NO back-bend (monotone a1(e)) -> 2D did not resolve the gauge transition at this b0')
    vA = 'FAIL'

print(f'\n(b) MATTER-BOX HELD (the U(1) failure test):')
mx = max(residb_all); mn = np.mean(residb_all)
print(f'    resid_b: max={mx:.4f}  mean={mn:.4f}   vs hwB=0.06   ->   max/hwB = {mx/0.06:.2f}')
vB = 'PASS' if mx < 0.06 else 'FAIL'
print(f'    a2 (eff kappa) range [{min(a2_all):.2f}, {max(a2_all):.2f}]  (should pin near physical kappa=6)')
print(f'    => (b) {vB}  (matter move holds the box; NO U(1)-style blow-up)' if vB == 'PASS'
      else f'    => (b) {vB}  (matter box BREACHED -> U(1) failure recurs)')

print(f'\nVERDICT: (a) {vA}  +  (b) {vB}  ->  '
      + ('2D COMPOSITION WORKS -> GO on the full wedge map' if vA in ('PASS', 'MARGINAL') and vB == 'PASS'
         else 'NO-GO -> 2D does not deliver; use 1D ladder + canonical chi_plaq'))
