#!/usr/bin/env python3
"""Loops at the same (kappa, beta): full theory (loops of U, loops of its nearest elements h) against the one-link cluster action (loops of h)."""
import sys, glob, re, numpy as np; sys.path.insert(0, "scripts"); from heff_beq import chi
def W(f, t): return np.array([l.split()[2:] for l in open(f) if l.startswith(t+" ")], float).reshape(-1, 3, 3).mean(0)
print("                   |  plaq  W22   W33  chi22 chi23 chi33")
for f in sorted(glob.glob("stage28/v_*_full.out")):
    for n, q, t in (("full U", f, "ULOOP"), ("full h", f, "LOOP"), ("1 link", f.replace("_full", "_one"), "LOOP"), ("+ plaq", f.replace("_full", "_plq"), "LOOP")):
        try: w = W(q, t); print(f"{f[10:-9]:22s} {n:9s} {w[0,0]:.4f} {w[1,1]:.5f} {w[2,2]:.6f} {chi(w,2,2):.3f} {chi(w,2,3):.3f} {chi(w,3,3):.3f}")
        except Exception as e: pass
