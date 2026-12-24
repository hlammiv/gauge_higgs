#!/usr/bin/env python3
"""Both edges of the frozen wedge of S_eff at fixed kappa, 1080 group. F_dis(beta) = int_0^beta dS/dbeta on hot starts (follows the disordered phase and, at large beta, the third state);
F_ord(beta) = 3 ln|H| - int_beta^bmax dS/dbeta on cold starts (at bmax the cold energy is ~0). Frozen where F_ord < F_dis. heff_wedge.py jobs|ana <L> <meas>"""
import sys, os, numpy as np
from scipy.interpolate import CubicSpline
mode, L, ms = sys.argv[1:4]; K = {"2.9": 14, "3": 14, "3.1": 14, "3.2": 16, "3.3": 16, "3.5": 18, "4": 24, "5": 40}; d = "stage23/wedge"
def grid(m): return [round(x, 3) for x in np.r_[np.arange(0, 1, .5), np.arange(1, 5, .5), np.arange(5, 8, .2), np.arange(8, 14, .5), np.arange(14, m+.01, 1. if m < 25 else 2.)] if x <= m+1e-9]
nm = lambda k, b, s: f"w_L{L}_k{k}_b{b:g}_{s}"
if mode == "jobs":
    for k, m in K.items():
        for i, b in enumerate(grid(m)):
            for s in ("hot", "cold"):
                if s == "hot" or b >= 5: print(f"{nm(k, b, s)}|1|build/heff S1080 {L} {k} {b:g} {s} {int(ms)//2} {ms} {7000+i}")
    sys.exit()
rd = lambda k, b, s: [float(v) for v in open(f"{d}/{nm(k, b, s)}.out").read().split("\n")[2].split()]
for k, m in K.items():
    try: B = np.array(grid(m)); h = np.array([rd(k, b, "hot") for b in B]); Bc = B[B >= 5]; c = np.array([rd(k, b, "cold") for b in Bc])
    except (FileNotFoundError, IndexError): print("kappa", k, "incomplete"); continue
    q = CubicSpline(B, h[:, 5]).antiderivative(); D = 3*np.log(1080)
    cum = np.r_[0, np.cumsum(np.diff(Bc)*(c[1:, 5]+c[:-1, 5])/2)]; Fo = D-(cum[-1]-cum); melt = c[:, 0] > .8; Fd = q(Bc)-q(0); diff = Fo-Fd
    j = np.flatnonzero(melt); st = j[-1]+1 if len(j) else 0; cr = [Bc[i]-diff[i]*(Bc[i+1]-Bc[i])/(diff[i+1]-diff[i]) for i in range(st, len(Bc)-1) if diff[i]*diff[i+1] < 0]; i = st+np.argmin(diff[st:])
    print(f"kappa {k} L={L}: cold phase stable from beta {Bc[st]:g}; min(F_ord - F_dis) = {diff[i]:+.3f} at beta {Bc[i]:g}; crossings", " ".join(f"{x:.2f}" for x in cr) or "none", "| a_hot", " ".join(f"{b:g}:{x:.2f}" for b, x in list(zip(B, h[:, 0]))[14::4]))
