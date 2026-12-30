#!/usr/bin/env python3
"""glueball_points.py <label=glob,glob,...> ...: finished runs only; sqrt(sigma), 0++ and 2++ from C(1)/C(2) and C(2)/C(3), first 6 of 20 blocks dropped; appended to stage42/points.txt."""
import sys, glob, numpy as np; sys.path.insert(0, "scripts"); import glueball as G; G.SKIP = 6
from concurrent.futures import ProcessPoolExecutor
def run(a):
    l, p = a.split("="); fs = [f for q in p.split(",") for f in sorted(glob.glob(q)) if glob.glob(f[:-4]+".done")]; o = G.analyse("+".join(fs))[5]
    return f"{l} runs {len(fs)} sq {o['sig'][0]:.4f} {o['sig'][1]:.4f}"+"".join(f"  {c} {o[c][2][1]:.3f} {o[c][3][1]:.3f} {o[c][2][2]:.3f} {o[c][3][2]:.3f}" for c in ("0++", "2++"))
if __name__ == "__main__":
    with ProcessPoolExecutor(4) as ex:
        for r in ex.map(run, sys.argv[1:]): print(r, flush=True); open("stage42/points.txt", "a").write(r+"\n")
