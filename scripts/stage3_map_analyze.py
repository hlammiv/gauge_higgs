#!/usr/bin/env python3
"""Stage 3 map: cold and hot plaquettes side by side; '*' = differ by > 0.02 and > 5 sigma. stage3_map_analyze.py <dir> <L>"""
import sys, os
d, L = sys.argv[1:3]
for k in (1, 2, 3, 4, 6, 8, 12):
    r = {}
    for s in ('cold', 'hot'):
        f = f"{d}/s3map_L{L}_k{k}_{s}.out"
        for l in open(f) if os.path.exists(f) else []:
            if l[:1].isdigit(): x = list(map(float, l.split())); r.setdefault(x[0], {})[s] = x
    print(f"L={L} kappa={k}\n  beta  cold    hot     W_cold W_hot  tau_c tau_h")
    for b in sorted(r):
        c, h = r[b].get('cold'), r[b].get('hot')
        if c and h: print(f"  {b:.1f} {c[1]:.4f} {h[1]:.4f}{'*' if abs(c[1]-h[1]) > max(.02, 5*(c[2]**2+h[2]**2)**.5) else ' '} {c[5]:.4f} {h[5]:.4f} {c[3]:5.0f} {h[3]:5.0f}")
