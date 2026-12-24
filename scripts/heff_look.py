#!/usr/bin/env python3
"""Rough freezing line of S_eff on a (beta, eps = 1/kappa) grid. Free-energy difference D between the disordered and frozen phase: D = 0 at (beta_H, 0); its differences between neighbouring grid points
(trapezoid of dS/dbeta or dS/deps) are fitted by least squares using ONLY points where both phases survive. heff_look.py <group> <L> <meas> <betas> <epss>; runs what is missing, 10 at a time."""
import sys, os, subprocess, numpy as np
from concurrent.futures import ThreadPoolExecutor
g, L, ms = sys.argv[1], sys.argv[2], int(sys.argv[3]); bH, true = {"2T": (2.15463, {20: 2.2015, 12: 2.2358, 8: 2.2840, 6: 2.3390, 4: 2.4806, 3: 2.6777, 2.5: 2.873}), "S1080": (4.04128, {20: 4.2306, 12: 4.3885, 8: 4.6687, 6: 5.157, 5: 5.769, 4.5: 6.344, 4: 7.196, 3.5: 8.536})}[g]
B = sorted([bH]+[float(x) for x in sys.argv[4].split(",")]); E = [float(x) for x in sys.argv[5].split(",")]
def run(a):
    b, e, st = a; f = f"stage22/look/{g}_L{L}_b{b:g}_e{e:g}_{st}_m{ms}.out"
    if not os.path.exists(f): o = subprocess.run(["nice", "-n", "19", "build/heff", g, L, repr(1/e) if e else "inf", repr(b), st, str(ms//2), str(ms), "1"], capture_output=True, text=True).stdout; open(f, "w").write(o)
    return a, [float(x) for x in open(f).read().split("\n")[2].split()]
with ThreadPoolExecutor(10) as p: R = dict(p.map(run, [(b, e, s) for b in B for e in E for s in ("hot", "cold")]))
ok = {(i, j): R[b, e, "hot"][0]-R[b, e, "cold"][0] > 1.2 and R[b, e, "cold"][0] < .8 for i, b in enumerate(B) for j, e in enumerate(E)}
z = (B.index(bH), 0); seen, st = {z}, [z]; dif = lambda i, j, c: R[B[i], E[j], "hot"][c]-R[B[i], E[j], "cold"][c]; eq = []
while st:
    i, j = st.pop()
    for a, b in ((i+1, j), (i, j+1), (i-1, j), (i, j-1)):
        if ok.get((a, b)):
            c, h = (5, B[a]-B[i]) if a != i else (7, E[b]-E[j]); eq.append(((i, j), (a, b), h*(dif(i, j, c)+dif(a, b, c))/2))
            if (a, b) not in seen: seen.add((a, b)); st.append((a, b))
ix = {n: k for k, n in enumerate(sorted(seen))}; A = np.zeros((len(eq)+1, len(ix))); y = np.zeros(len(eq)+1); A[-1, ix[z]] = 1
for r, (m, n, d) in enumerate(eq): A[r, ix[n]] = 1; A[r, ix[m]] = -1; y[r] = d
s = np.linalg.lstsq(A, y, rcond=None)[0]; D = {n: s[k] for n, k in ix.items()}; print(g, "L", L, "points with both phases", len(ix), "rms loop mismatch %.3f" % np.std(A[:-1]@s-y[:-1]))
print("a hot/cold (* = used); rows beta, columns 1/kappa\n        "+"".join(f"{e:^11g}" for e in E)); [print(f"{b:6.2f}  "+"".join(f"{R[b,e,'hot'][0]:.2f}/{R[b,e,'cold'][0]:.2f}{'*' if (i, j) in D else ' '} " for j, e in enumerate(E))) for i, b in enumerate(B)]
print("freezing line: kappa, beta_c of S_eff, full Higgs model (interpolated in 1/kappa)"); tk = np.array(sorted((1/k, v) for k, v in true.items()))
for j, e in enumerate(E):
    v = [(B[i], D[i, j]) for i in range(len(B)) if (i, j) in D]
    for (b0, d0), (b1, d1) in zip(v, v[1:]):
        if e and d0 < 0 <= d1: print(f"  {1/e:6.2f}  {b0-d0*(b1-b0)/(d1-d0):.3f}  {np.interp(e, tk[:, 0], tk[:, 1]):.3f}" if e <= tk[-1, 0]+1e-9 else f"  {1/e:6.2f}  {b0-d0*(b1-b0)/(d1-d0):.3f}")
