#!/usr/bin/env python3
"""Expansion in beta at fixed kappa (exact single-link weights), from the nodes of stage27/cf: <S>_b (dis) - <S>_b (frozen) as a polynomial in b; F truncated at beta^n against the exact value, at beta = 5.7."""
import glob, re, numpy as np
def nodes(f, b, n=6):
    s = open(f).read()
    if "\nF " not in s: return None
    x = (1-np.polynomial.legendre.leggauss(n)[0])/2*b; x = np.sort(x); y = [float(t) for t in s.split("nodes(<S>):")[1].split("\nF")[0].split()]; return x, np.array(y)
for g in ("S108", "S216", "S648", "S1080"):
    for k in (3, 4, 5, 6, 8, 12, 20):
        X, Y = [], []
        for b in (4, 5.7):
            try: c = nodes(f"stage27/cf/{g}_cold_k{k}_b{b}.out", b); d = nodes(f"stage27/cf/{g}_dis1_k{k}_b{b}.out", b)
            except FileNotFoundError: continue
            if c and d: X += list(c[0]); Y += list(d[1]-c[1])
        if len(X) < 12: continue
        p = np.polynomial.Polynomial.fit(X, Y, 5).convert().coef; r = np.std(np.polyval(p[::-1], X)-Y); B = 5.7; F = [p[i]*B**(i+1)/(i+1) for i in range(6)]; ex = sum(F)
        print(f"{g} kappa {k}: exact {ex:.3f}; truncated at beta^1..4:", " ".join(f"{sum(F[:n]):.3f} ({100*(sum(F[:n])/ex-1):+.1f}%)" for n in (1, 2, 3, 4)), f"| fit scatter {r:.4f}")
