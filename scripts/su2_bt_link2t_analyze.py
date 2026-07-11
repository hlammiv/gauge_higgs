#!/usr/bin/env python3
"""KERNEL-FREE 2T weights: group the 24 nearest-2T-element assignment counts by half-trace.
No kernel, no fit -- each reduced link is classified in full SU(2). Misassignment is measured by the
`closeness` histogram (=1 iff exactly on a 2T element). Weights normalized so n(0)=6.
  usage: su2_bt_link2t_analyze.py <file_or_dir> ...
"""
import sys, glob, os, re
import numpy as np

ORDER = [-1.0, -0.5, 0.0, 0.5, 1.0]
TGT = {-1.0: 1, -0.5: 8, 0.0: 6, 0.5: 8, 1.0: 1}

def analyze(fn):
    counts = {}; close = []
    kap = beta = np.nan
    for ln in open(fn):
        if ln.startswith('# 2T-assignment'):
            m = re.search(r'kappa=([\d.]+) beta=([\d.]+)', ln)
            if m: kap, beta = float(m.group(1)), float(m.group(2))
        elif ln.startswith('# CL'):
            p = ln.split(); close.append((float(p[2]), float(p[4])))
        elif not ln.startswith('#') and ln.strip():
            p = ln.split(); ht = round(float(p[1]), 3); counts[ht] = counts.get(ht, 0) + int(p[2])
    w = {k: counts.get(k, 0) for k in ORDER}
    return kap, beta, w, np.array(close)

files = []
for a in sys.argv[1:]:
    files += glob.glob(os.path.join(a, 'l2t_*.dat')) if os.path.isdir(a) else [a]
files = sorted(files, key=lambda f: (float(re.search(r'_k([\d.]+)_', f).group(1)),
                                     float(re.search(r'_b([\d.]+?)[._]', f).group(1))))
print(f"{'kap':>4} {'beta':>4} {'L':>2} | {'w(-1)':>6} {'w(-1/2)':>7} {'w(0)':>5} {'w(1/2)':>7} {'w(1)':>6} | "
      f"{'n0/nhalf':>8} | {'misassign%':>10} | verdict")
print(f"{'2T':>12} | {1:>6} {8:>7} {6:>5} {8:>7} {1:>6} |    {0.75:>5.2f}")
print(f"{'Q12':>12} | {1:>6} {2:>7} {6:>5} {2:>7} {1:>6} |    {3.0:>5.2f}")
print("-" * 92)
agg = []
for fn in files:
    kap, beta, w, close = analyze(fn)
    L = int(re.search(r'_L(\d+)_', fn).group(1))
    sc = 6.0 / w[0.0] if w[0.0] else 1.0
    nn = [w[k] * sc for k in ORDER]
    r0 = w[0.0] / (0.5 * (w[-0.5] + w[0.5])) if (w[-0.5] + w[0.5]) else np.nan
    # misassignment proxy: closeness density mass below 0.85
    if len(close):
        cx, cd = close[:, 0], close[:, 1]
        mis = cd[cx < 0.85].sum() / cd.sum() * 100 if cd.sum() else np.nan
    else:
        mis = np.nan
    verdict = '2T' if r0 < 1.5 else ('Q12' if r0 > 2.2 else '?')
    print(f"{kap:>4.0f} {beta:>4.2f} {L:>2} | {nn[0]:>6.2f} {nn[1]:>7.2f} {nn[2]:>5.2f} {nn[3]:>7.2f} "
          f"{nn[4]:>6.2f} | {r0:>8.3f} | {mis:>9.1f}% | {verdict}")
    agg.append(nn)
if agg:
    m = np.mean(agg, axis=0); s = np.std(agg, axis=0)
    print("-" * 92)
    print(f"{'MEAN':>12} | " + " ".join(f"{m[i]:.2f}±{s[i]:.2f}" for i in range(5)) + "   vs 2T {1,8,6,8,1}")
