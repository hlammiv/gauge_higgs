#!/usr/bin/env python3
"""Extract background-subtracted PEAK WEIGHTS at the 2T values {-1,-1/2,0,+1/2,+1} from a
unitary-gauge link half-trace histogram, and the Q12-vs-2T discriminator n(0)/n(+-1/2):
   2T  {1,8,6,8,1}: n(0)/n(+-1/2) = 6/8 = 0.75  (+-1/2 peaks BIGGER than the 0 peak)
   Q12 {1,2,6,2,1}: n(0)/n(+-1/2) = 6/2 = 3.0   (0 peak 3x bigger)
Read best at LARGE kappa + SMALL beta (localized links, gauge-disordered -> minimal Boltzmann tilt).
  usage: su2_bt_linkhist_weights.py <file_or_dir> ...
"""
import sys, glob, os, re
import numpy as np

TWOT = [-1.0, -0.5, 0.0, 0.5, 1.0]
VALLEY = [-0.75, -0.25, 0.25, 0.75]   # midpoints between 2T values = continuum background anchors
HALF = 0.11                            # peak integration half-window

def load(fn):
    x, d = [], []
    kap = beta = np.nan
    for ln in open(fn):
        if ln.startswith('#'):
            m = re.search(r'kappa=([\d.]+) beta=([\d.]+)', ln)
            if m: kap, beta = float(m.group(1)), float(m.group(2))
            continue
        p = ln.split()
        if len(p) >= 3: x.append(float(p[0])); d.append(float(p[2]))
    return kap, beta, np.array(x), np.array(d)

def peak_weight(x, d, c, dx):
    """integrated density in [c-HALF,c+HALF] minus a linear background from the two adjacent valleys."""
    m = np.abs(x - c) <= HALF
    area = np.sum(d[m]) * dx
    # background under the peak: interpolate valley densities at c-0.25 and c+0.25 (clip to [-1,1])
    def valdens(v):
        v = max(-0.999, min(0.999, v)); i = np.argmin(np.abs(x - v)); return d[i]
    bg = 0.5 * (valdens(c - 0.25) + valdens(c + 0.25))
    bg_area = bg * (2 * HALF)
    return max(0.0, area - bg_area), area

def analyze(fn):
    kap, beta, x, d = load(fn)
    if len(x) < 20: return None
    dx = x[1] - x[0]
    w = {c: peak_weight(x, d, c, dx)[0] for c in TWOT}
    whalf = 0.5 * (w[-0.5] + w[0.5]) if (w[-0.5] + w[0.5]) > 0 else np.nan
    wone = 0.5 * (w[-1] + w[1])
    r0 = w[0.0] / whalf if whalf > 0 else np.nan
    r1 = wone / whalf if whalf > 0 else np.nan
    return dict(kap=kap, beta=beta, w=w, r0=r0, r1=r1)

files = []
for a in sys.argv[1:]:
    files += glob.glob(os.path.join(a, 'link_*.dat')) if os.path.isdir(a) else [a]
files = sorted(files, key=lambda f: (float(re.search(r'_k([\d.]+)_', f).group(1)),
                                     float(re.search(r'_b([\d.]+?)[._]', f).group(1))))
print(f"{'kappa':>6} {'beta':>5} | {'w(-1)':>6} {'w(-1/2)':>7} {'w(0)':>6} {'w(1/2)':>7} {'w(1)':>6} | "
      f"{'n(0)/n(1/2)':>11} {'n(1)/n(1/2)':>11}  verdict")
print("-" * 100)
print(f"{'2T target':>12} |                                              |    {0.75:>11.2f} {0.125:>11.3f}  (±½ dominate)")
print(f"{'Q12 target':>12} |                                              |    {3.0:>11.2f} {0.5:>11.3f}  (0 dominates)")
print("-" * 100)
for fn in files:
    r = analyze(fn)
    if not r: continue
    w = r['w']
    verdict = '2T' if r['r0'] < 1.5 else ('Q12' if r['r0'] > 2.2 else 'ambiguous')
    print(f"{r['kap']:>6.1f} {r['beta']:>5.2f} | {w[-1]:>6.3f} {w[-0.5]:>7.3f} {w[0.0]:>6.3f} {w[0.5]:>7.3f} "
          f"{w[1]:>6.3f} | {r['r0']:>11.2f} {r['r1']:>11.3f}  {verdict}")
