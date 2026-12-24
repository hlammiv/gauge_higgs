#!/usr/bin/env python3
"""Crystal branches with fluctuations. heff_cry.py jobs <group> <meas> | (import) Fcry(g, k). For each kappa and each candidate crystal (lowest end states of heff_ground.py at r = .3, 1, 2, 3, 4, 5, 6; b1/b2 there): runs on 4^4 started from it, beta grid from b2 = .35/1.1 (SU2/SU3) to bq (b2 = 4/6), where it does not move.
F = 3 ln|H| + E(state) at bq - int_beta^bq dS/dbeta."""
import sys, glob, re, os, numpy as np
sys.path.insert(0, "scripts"); import heff_dis as h
def ends(g):
    P = []
    for f in sorted(glob.glob(f"stage25/gs/{g}_L4_r*_s*.out")):
        t = open(f).read()
        if "ms/sweep" in t and os.path.getsize(f[:-4]+".cfg") > 100: v = [float(x) for x in next(l for l in t.split("\n") if re.match(r"-?\d", l)).split()]; P.append((v[0], v[3], f[:-4]+".cfg"))
    if g == "S1080": P.append((2.763932, 8.98, "stage25/crystal_S1080_L4.cfg"))
    return P
def cands(g): P = ends(g); return sorted({min(P, key=lambda p: r*p[0]-p[1]) for r in (.3, 1, 2, 3, 4, 5, 6)})
def grid(g, k): lo, hi = (.35, 4.) if g[0] == "2" else (1.1, 6.); g0 = h.par(g)[3]; return np.geomspace((lo*k/g0)**.5, (hi*k/g0)**.5, 20)
if __name__ == "__main__":
    g, ms = sys.argv[2], int(sys.argv[3]); ks = sorted({re.search(r"_k([\d.]+)_b", f)[1] for f in glob.glob(f"stage25/dis/d_{g}_L6_*.done")}, key=float)
    os.makedirs("stage25/cryb", exist_ok=True)
    with open(f"stage25/cryb/cand_{g}.txt", "w") as fh:
        for i, (a, x, f) in enumerate(cands(g)):
            fh.write(f"{i} {a} {x} {f}\n"); name = f"stage25/cryb/{g}_c{i}.cfg"; open(name, "wb").write(open(f, "rb").read())
            for k in ks:
                for b in grid(g, float(k)): print(f"c_{g}_c{i}_k{k}_b{b:.4g}|1|HE_TS={ms//5} build/heff {g} 4 {k} {b:.4g} {name} {ms//4} {ms} 41")
