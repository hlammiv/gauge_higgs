#!/usr/bin/env python3
"""battery41.py [map]: T_c / sqrt(sigma) with the 4-term action (stage39/P4.txt; files named S648p, S1080p, S216p). Strengths from the measured 12^4 map b(s): five around the known SU(3) transition b_c(T = 6) = 5.894, b_c(8) = 6.0625
(b_c -.04 .. +.04), tension with glueball loops at b_c -+ .025. Jobs on stdout."""
import sys, numpy as np; sys.path.insert(0, "scripts"); sys.argv = sys.argv[:1]+["stage41"]+sys.argv[1:]
from poly_fss import bmap
c = open("stage39/P4.txt").read().strip(); h = "build/la/heff"
for g in ("S648", "S1080", "S216"):
    M = bmap(g+"p"); s, b = M[:, 0], M[:, 1:3].mean(1)
    if "map" in sys.argv: print(g, [(float(x), round(float(y), 3)) for x, y in zip(s, b)])
    k = (b > 5.65) & (b < 6.3); P = np.polyfit(b[k]-5.95, s[k], min(3, k.sum()-2)); S = lambda x: round(float(np.polyval(P, x-5.95)), 4)
    if "map" in sys.argv: print("   fit residual in s", np.abs(np.polyval(P, b[k]-5.95)-s[k]).max().round(4), "T=6", [S(5.894+d) for d in (-.04, -.02, 0, .02, .04)], "T=8", [S(6.0625+d) for d in (-.04, -.02, 0, .02, .04)]); continue
    for T, bc, L, nr, ms in ((8, 6.0625, 24, 4, 8000), (6, 5.894, 18, 3, 12000)):
        for r in range(1, nr+1):
            for d in (-.04, -.02, 0, .02, .04): x = S(bc+d); n = f"D_{g}p_{L}x{T}_{x}_r{r}"; print(f"{n}|1|OC_POLY=4 OC_SAVE=stage41/{n}.cfg {h} {g} {L}x{T} {c} {x} hot 1500 {ms} {410+r}")
        for r in range(1, 7):
            for d in (-.025, .025): x = S(bc+d); l, th, m = (18, 2500, 5000) if T == 8 else (14, 3000, 15000); print(f"T_{g}p_{l}_{x}_r{r}|1|OC_TOR=4 OC_TORN=5,14,30 OC_GLB=1 {h} {g} {l} {c} {x} hot {th} {m} {420+r}")
