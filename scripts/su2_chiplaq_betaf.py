#!/usr/bin/env python3
"""Boundary #2 the method-independent way: locate the freezing beta_f(kappa,L) from the canonical chi_plaq
specific-heat peak. Reads su2_bt_B/chiplaq/cp_L{L}_k{k}_b{b}_{hot,cold}.out (gh_string emits chi_plaq).

At a FIRST-ORDER freezing the hot (confined) and cold (frozen) starts peak at their respective SPINODALS;
the equilibrium beta_f is bracketed between them (and -> their midpoint as the metastability shrinks with L).
We report the hot-peak, cold-peak, and midpoint per (L,k); FSS the midpoint -> beta_f(kappa,inf).

  usage: su2_chiplaq_betaf.py [chiplaq_dir=su2_bt_B/chiplaq]
"""
import sys, glob, re, os, collections
import numpy as np

d = sys.argv[1] if len(sys.argv) > 1 else 'su2_bt_B/chiplaq'
rows = collections.defaultdict(dict)            # (L,k,start) -> {beta: chi_plaq}
for f in glob.glob(os.path.join(d, 'cp_L*_k*_b*_*.out')):
    m = re.search(r'cp_L(\d+)_k([\d.]+)_b([\d.]+)_(hot|cold)', os.path.basename(f))
    if not m:
        continue
    L, k, b, st = int(m.group(1)), float(m.group(2)), float(m.group(3)), m.group(4)
    t = open(f).read()
    cp = re.search(r'chi_plaq = ([\d.eE+-]+)', t)
    if cp:
        rows[(L, k, st)][b] = float(cp.group(1))

def peak(bc):                                   # quadratic-refined argmax of chi(beta)
    if len(bc) < 3:
        return None
    bs = np.array(sorted(bc)); ch = np.array([bc[b] for b in bs])
    i = int(np.argmax(ch))
    if 0 < i < len(bs) - 1:                     # 3-point parabola vertex
        x0, x1, x2 = bs[i-1:i+2]; y0, y1, y2 = ch[i-1:i+2]
        den = (y0 - 2*y1 + y2)
        if abs(den) > 1e-12:
            return x1 - 0.5 * (bs[i+1]-bs[i]) * (y2 - y0) / den
    return bs[i]

Ls = sorted({L for (L, k, s) in rows})
ks = sorted({k for (L, k, s) in rows})
print(f'{"L":>3} {"kappa":>6} {"hot-peak":>9} {"cold-peak":>10} {"midpoint(beta_f)":>17}')
mid = collections.defaultdict(dict)             # L -> {k: beta_f_mid}
for L in Ls:
    for k in ks:
        ph = peak(rows.get((L, k, 'hot'), {}))
        pc = peak(rows.get((L, k, 'cold'), {}))
        if ph is None and pc is None:
            continue
        m_ = np.mean([x for x in (ph, pc) if x is not None])
        mid[L][k] = m_
        sh = f'{ph:.3f}' if ph else '   --'
        sc = f'{pc:.3f}' if pc else '   --'
        print(f'{L:>3} {k:>6} {sh:>9} {sc:>10} {m_:>17.3f}')

# FSS midpoint(L4)+midpoint(L6) -> inf via beta_f(L)=binf - c/L^4
if 4 in mid and 6 in mid:
    print(f'\nFSS beta_f(kappa,inf)  [midpoint, binf = b6 + (b6-b4)/((6/4)^4-1)]:')
    r = (6/4)**4
    for k in ks:
        if k in mid[4] and k in mid[6]:
            b4, b6 = mid[4][k], mid[6][k]
            binf = b6 + (b6 - b4) / (r - 1)
            print(f'  k={k}: L4={b4:.3f} L6={b6:.3f} -> binf={binf:.3f}')
else:
    print('\n(L6 not complete yet -> L4 midpoints only; FSS pending)')
