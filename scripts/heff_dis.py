#!/usr/bin/env python3
"""Hot-start runs in beta at fixed kappa for F of the disordered phase. heff_dis.py jobs <group> <L> <meas> [kappa ...]. beta grid: 30 points up to b2 = g0 beta^2/kappa = 3.6; default kappas = c0 x 1.35 ... 7"""
import sys, numpy as np
GR = {"2T": (2, 24, 12), "2O": (2, 48, 20), "2I": (2, 120, 42), "S108": (3, 108, 8), "S216": (3, 216, 12), "S648": (3, 648, 15), "S1080": (3, 1080, 18)}   # N, |H|, C2 of the Higgs irrep
def par(g): N, h, C2 = GR[g]; dG = N*N-1; return N, h, (N*N-1)/(2*N)*dG/C2, dG/(4*C2)   # c0, g0
F = [1.35, 1.7, 2.1, 2.6, 3.4, 4.2, 4.9, 5.4, 6, 7]
def kaps(g): return [f"{par(g)[2]*f:.3g}" for f in F]
def betas(g, k, n=30): b = (3.6*float(k)/par(g)[3])**.5; return [f"{b*i/(n-1):.4g}" for i in range(n)]
if __name__ == "__main__":
    g, L, ms = sys.argv[2], sys.argv[3], int(sys.argv[4])
    for k in sys.argv[5:] or kaps(g):
        for b in betas(g, k): print(f"d_{g}_L{L}_k{k}_b{b}|1|HE_TS={ms//10} build/heff {g} {L} {k} {b} hot {ms//4} {ms} 77")
