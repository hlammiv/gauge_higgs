#!/usr/bin/env python3
"""Path Higgs theory (t = 0) -> tuned discrete action (t = 1): stage33/P_<g>_t<t>_<start>.out. b of the h loops, plaquette, D = S(h) - beta P (d ln Z / dt), its fluctuation, drift; at the end the relative entropies per link of the two end points."""
import sys, glob, re, subprocess, numpy as np
TAG = sys.argv[1]
for g in sys.argv[2:]:
    R = []
    for f in sorted(glob.glob(f"stage33/{TAG}_{g}_t*.out")):
        s = open(f).read()
        if "ms/sweep" not in s: continue
        t = float(re.search(r"_t([\d.]+)_", f)[1]); st = f.split("_x")[-1][:-4]; V = int(re.search(r" L=(\d+)", s)[1])**4
        B = np.array([l.split()[1:] for l in s.split("\n") if l.startswith("BR")], float); D = (B[:, 1]-B[:, 0])/V; W = np.array([l.split()[2:] for l in s.split("\n") if l.startswith("LOOP")], float).mean(0); q = np.array([x.mean() for x in np.array_split(D, 10)])
        o = subprocess.run([sys.executable, "scripts/loopact_beq.py", f], capture_output=True, text=True).stdout; b = re.findall(r"b ([\d.]+)\(([\d.]+)\)", o); R.append((t, D.mean(), q.std()/3))
        print(f"{g:6s} t {t:.2f} {st:5s} h plaq {W[0]:.4f}  b "+"  ".join(f"{x}({e})" for x, e in b)+f"  D/site {D.mean():8.3f}({q.std()/3:.3f}) var*V {V*D.var():6.1f}  halves {D[:len(D)//2].mean():.3f} {D[len(D)//2:].mean():.3f}  Re Tr M/N {B[:, 2].mean():.4f}")
    if False:
        T = sorted({r[0] for r in R}); d = np.array([np.mean([r[1] for r in R if r[0] == t]) for t in T]); I = np.trapezoid(d, T); print(f"   {g}: relative entropy per link, Higgs->tuned {(I-d[0])/4:.3f}, tuned->Higgs {(d[-1]-I)/4:.3f}")
