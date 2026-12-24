#!/usr/bin/env python3
"""Large-beta edge of the frozen wedge of S_eff (Sigma(1080)) on a path that avoids the frozen phase: F of the third state = int_0^beta dS/dbeta at kappa = 2.9 (never freezes), then int dS/deps along kappa at fixed beta;
for beta > 14 continued in beta at kappa = 4, 5. Compared with F_ord of the cold runs. Uses the heff_wedge.py runs. heff_wedge2.py <L>"""
import sys, numpy as np
from scipy.interpolate import CubicSpline
exec(open("scripts/heff_wedge.py").read().split("rd = lambda")[0].replace("mode, L, ms = sys.argv[1:4]", "mode, L, ms = 'ana', sys.argv[1], '1'"))
rd = lambda k, b, s: [float(v) for v in open(f"{d}/{nm(k, b, s)}.out").read().split("\n")[2].split()]
D = 3*np.log(1080); KS = ["2.9", "3", "3.1", "3.2", "3.3", "3.5", "4", "5"]
def ford(k):
    B = [b for b in grid(K[k]) if b >= 5]; c = np.array([rd(k, b, "cold")[5] for b in B]); cum = np.r_[0, np.cumsum(np.diff(B)*(c[1:]+c[:-1])/2)]; return dict(zip(B, D-(cum[-1]-cum)))
FO = {k: ford(k) for k in KS}; B = np.array(grid(14)); F0 = CubicSpline(B, [rd("2.9", b, "hot")[5] for b in B]).antiderivative(); T = {}
print("F_ord - F_third; frozen where negative. L =", L); print("beta  "+" ".join(f"k={k:>4s}" for k in KS)+"   edge kappa")
for b in (8.5, 9, 9.5, 10, 11, 12, 13, 14):
    g = np.array([rd(k, b, "hot")[7] for k in KS]); e = np.array([1/float(k) for k in KS]); F = F0(b)-F0(0)+np.r_[0, np.cumsum(np.diff(e)*(g[1:]+g[:-1])/2)]; df = np.array([FO[k][b] for k in KS])-F
    for k, f in zip(KS, F): T[k, b] = f
    i = next((i for i in range(len(KS)-1) if df[i] > 0 >= df[i+1]), None); ec = None if i is None else 1/(e[i]+(e[i+1]-e[i])*df[i]/(df[i]-df[i+1])); print(f"{b:5g} "+" ".join(f"{x:6.2f}" for x in df), f"  {ec:.2f}" if ec else "  -", "| a", " ".join(f"{rd(k, b, 'hot')[0]:.2f}" for k in KS))
for k in ("4", "5"):
    b = [x for x in grid(K[k]) if x >= 14]; h = np.array([rd(k, x, "hot")[5] for x in b]); F = T[k, 14]+np.r_[0, np.cumsum(np.diff(b)*(h[1:]+h[:-1])/2)]; df = np.array([FO[k][x] for x in b])-F; i = next((i for i in range(len(b)-1) if df[i] < 0 <= df[i+1]), None)
    print(f"kappa {k}: edge beta", f"{b[i]-df[i]*(b[i+1]-b[i])/(df[i+1]-df[i]):.2f}" if i is not None else "outside", "| diff at 14:", round(df[0], 2))
