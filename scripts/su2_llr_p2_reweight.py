#!/usr/bin/env python3
"""P2 rigorous check: does the LLR-reconstructed density rho(B) reweight to the CANONICAL <L_link>(kappa)?

LLR gives a2(B) = -(1/2) d ln rho / dB_ext  (driver convention: weight exp(+2 a2 B_ext), B_ext=b*nbond).
=> ln rho(B_ext) = -2 * integral a2 dB_ext.  Canonical P_kappa(B) ∝ rho(B) exp(2 kappa B_ext); the reweighted
<b>(kappa) = sum b*P / sum P must equal the directly-measured canonical <L_link>(kappa). This is the proper
DOS validation (integrates the full distribution, not the saddle). U(1) FAILED it (reweighted kappa wrong).

  usage: su2_llr_p2_reweight.py <llr_baxis_out> <canon_beta> [canon_dir=su2_bt_B/canon]
example: su2_llr_p2_reweight.py su2_bt_B/gateB_L4_b1.60_3b.out 1.60
"""
import sys, os, glob, re
import numpy as np

llr_fn   = sys.argv[1]
cbeta    = sys.argv[2]                       # string like "1.60"
cdir     = sys.argv[3] if len(sys.argv) > 3 else 'su2_bt_B/canon'
NBOND    = 4 * 4**4                           # D*vol for L=4 (D=4)

# ---- LLR a2(b): use the pass with the SMALLER resid at each b (hot for low-b, cold for high-b) ----
rows = []
for ln in open(llr_fn):
    if ln.startswith('#'): continue
    p = ln.split()
    if len(p) >= 9: rows.append([float(x) for x in p[:9]])   # b0 B0 a2 acc resid meanB plaq Llink side
a = np.array(rows)
best = {}
for r in a:
    key = round(r[0], 4)
    if key not in best or r[4] < best[key][4]:
        best[key] = r
cells = np.array(sorted(best.values(), key=lambda r: r[5]))   # sort by meanB
bmean = cells[:, 5]; a2 = cells[:, 2]
Bext  = bmean * NBOND
# ln rho(B_ext) = -2 * cumulative integral of a2 dB_ext
lnrho = np.concatenate([[0.0], np.cumsum(-2.0 * 0.5 * (a2[1:] + a2[:-1]) * np.diff(Bext))])

# ---- canonical <L_link>(kappa) on the CONFINED (hot) branch ----
canon = []
for fn in sorted(glob.glob(os.path.join(cdir, f'gx_b{cbeta}_k*_hot.out'))):
    m = re.search(r'_k([\d.]+)_hot', fn); t = open(fn).read()
    ll = re.search(r'L_link = ([\d.eE+-]+)', t)
    if m and ll: canon.append((float(m.group(1)), float(ll.group(1))))
canon.sort()
ck = np.array([c[0] for c in canon]); cb = np.array([c[1] for c in canon])

# ---- reweight LLR rho(B) to each kappa, compare <b>(kappa) ----
print(f'LLR file: {llr_fn}   beta={cbeta}   b-range [{bmean.min():.3f},{bmean.max():.3f}]')
print(f'{"kappa":>6} {"canon <b>":>10} {"LLR-rw <b>":>11} {"db":>8}   {"| direct a2(b)->kappa":>22}')
devs = []
for kap, bcan in zip(ck, cb):
    if bcan < bmean.min() or bcan > bmean.max():       # only where the LLR DOS covers it
        continue
    w = lnrho + 2.0 * kap * Bext
    w -= w.max()
    P = np.exp(w)
    brw = np.sum(bmean * P) / np.sum(P)
    # direct: invert a2(b) at b=bcan -> the kappa LLR would assign
    a2_at = np.interp(bcan, bmean, a2)
    devs.append(brw - bcan)
    print(f'{kap:>6.2f} {bcan:>10.4f} {brw:>11.4f} {brw-bcan:>8.4f}   | a2({bcan:.3f})={a2_at:.3f} vs kappa={kap:.2f}  d={a2_at-kap:+.2f}')
if devs:
    devs = np.array(devs)
    print(f'\nreweighted <b> vs canonical: mean|db|={np.mean(np.abs(devs)):.4f}  max|db|={np.max(np.abs(devs)):.4f}')
    print('PASS if reweighted <b>(kappa) tracks canonical <b>(kappa) (max|db| << cell spacing ~0.036).')
