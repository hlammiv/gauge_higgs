#!/usr/bin/env python3
"""2T line at kappa 1.5-3: K and I from the scan, gap DeltaE(beta) from stage10g (rule 2 of stage10_rules.md)."""
import re, glob, subprocess, numpy as np
o = subprocess.run(["python3", "scripts/global_analyze.py", "2T", "stage10", "s10", "6"], capture_output=True, text=True).stdout; res = {}
for L in (6, 8):
    for k in ("1.5", "1.75", "2", "2.5", "3"):
        m = re.search(rf"L={L} kappa={k} +K=([\d.]+)\(([\d.]+),([\d.]+)\)", o)
        if not m: continue
        s = open(f"stage10/s10_L{L}_k{k}.out").read(); I, sI, bs = [float(x) for x in re.search(r"betastar=([\d.]+)", s).groups()] and (*[float(x) for x in re.search(r"I=([\d.]+)\(([\d.]+)\)", s).groups()], float(re.search(r"betastar=([\d.]+)", s)[1]))
        G = {}
        for f in glob.glob(f"stage10g/g_L{L}_k{k}_b*_*.out"):
            t = open(f).read().strip().split("\n")[-1].split(); G.setdefault(float(t[6-0]) if False else float(re.search(r"_b([\d.]+)_", f)[1]), {})[f.split("_")[-1][:-4]] = (6*(1-float(t[8])), 6*float(t[9]))
        b = np.array(sorted(G)); g = np.array([G[x]["hot"][0]-G[x]["cold"][0] for x in b]); e = np.array([np.hypot(G[x]["hot"][1], G[x]["cold"][1]) for x in b]); p = np.polyfit(b-bs, g, 1); K, s1, s2 = map(float, m.groups())
        R = 3*np.log(24)+K-I; x = R/np.polyval(p, 0)                       # int_0^x gap = R
        for _ in range(60): x -= (p[0]*x*x/2+p[1]*x-R)/(p[0]*x+p[1])
        gap = p[0]*x+p[1]; er = np.sqrt(sI**2+s1**2+s2**2+(abs(x)*e.max())**2)/gap; res[L, k] = (bs+x, er); print(f"L={L} kappa={k:4s} beta*={bs:.2f} gaps {dict(zip(b.tolist(), g.round(3).tolist()))}  R={R:+.4f}  beta_c={bs+x:.4f}({er:.4f})")
for k in ("1.5", "1.75", "2", "2.5", "3"):
    if (8, k) in res and (6, k) in res: b, e = res[8, k]; d = b-res[6, k][0]; print(f"kappa={k}: beta_c = {b:.4f} +- {np.hypot(e, d):.4f}  (8^4 - 6^4 = {d:+.4f})")
