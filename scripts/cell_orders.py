#!/usr/bin/env python3
"""Order-by-order test at fixed h (stage27/cf): D = (F_exact - F_LO)[disordered] - (same)[frozen], per site. Tends to A/kappa^2 as kappa grows; A = next order. Also what D means for the freezing line: beta shift = -D/(dF/dbeta difference)."""
import glob, re, numpy as np, sys
R = {}
for f in glob.glob("stage27/cf/*_k*_b*.out"):
    m = re.search(r"/(\w+?)_(cold|dis\d)_k([\d.]+)_b([\d.]+)\.out", f); l = [x for x in open(f) if x.startswith("F ")]
    if l: t = l[0].split(); R[m[1], m[2], float(m[3]), float(m[4])] = [float(t[i]) for i in (5, 7, 9, 10, 12)]   # a x exact err LO
for g in ("S108", "S216", "S648", "S1080"):
    for b in (4, 5.7):
        print(f"{g} beta {b}\n  kappa  exact(dis-frozen)  LO     D        D*kappa^2 (dis1, dis2)")
        for k in (20, 12, 8, 6, 5, 4, 3):
            c = R.get((g, "cold", k, b)); o = []
            for s in ("dis1", "dis2"):
                d = R.get((g, s, k, b))
                if c and d: o.append((d[2]-c[2], d[4]-c[4], np.hypot(d[3], c[3])))
            if o: print(f"  {k:5g}  {o[0][0]:8.4f}({o[0][2]:.4f}) {o[0][1]:8.4f} {o[0][0]-o[0][1]:+.4f}  ", "  ".join(f"{(e-l)*k*k:+.2f}({s*k*k:.2f})" for e, l, s in o))
