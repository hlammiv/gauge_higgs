#!/usr/bin/env python3
"""Free-energy gap disordered - frozen at fixed links, beta 5.7: exact, leading order, mean-field links (stage27/mf)."""
import glob, re, sys
def rd(d, g, w, k):
    try: t = [l for l in open(f"stage27/{d}/{g}_{w}_k{k}_b5.7.out") if l.startswith("F ")][0].split(); return float(t[9]), float(t[10]), float(t[12])
    except (OSError, IndexError): return None
print("group kappa  exact        LO             mean field")
D = sys.argv[1] if len(sys.argv) > 1 else "mf"
for g in ("S108", "S216", "S648", "S1080"):
    for k in (3, 4, 5, 8):
        e, m = ([rd(d, g, w, k) for w in ("dis1", "cold")] for d in ("cf", D))
        if None in e or None in m: continue
        x, y, z = e[0][0]-e[1][0], e[0][2]-e[1][2], m[0][0]-m[1][0]; print(f"{g:6s} {k}  {x:7.3f}  {y:7.3f} ({100*(y/x-1):+.1f}%)  {z:7.3f} ({100*(z/x-1):+.1f}%)")
