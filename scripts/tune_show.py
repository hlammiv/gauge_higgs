#!/usr/bin/env python3
"""looptune runs: last iterations against the targets.  tune_show.py <files>"""
import sys, re, numpy as np
for f in sys.argv[1:]:
    L = open(f).read().split("\n"); T = next(np.array(l.split()[1:], float) for l in L if l.startswith("TARGET")); I = [l for l in L if l.startswith("IT")]; fr = sum(l == "FROZEN" for l in L)
    O = np.array([l.split(" O ")[1].split(" | ")[0].split() for l in I], float); C = np.array([l.split("| C ")[1].split() for l in I], float); ok = [i for i in range(len(I)) if O[i, 0] < T[0]+.15][-6:]
    print(f"{f}: {len(I)} iterations, {fr} frozen, {I[-1].split(' O ')[0]}\n  Re of plaq rect chair par: now", O[ok].mean(0)[::5].round(4), "target", T[::5], "\n  C", *["[" + " ".join("%.3f" % x for x in C[ok[-1]][5*k:5*k+5]) + "]" for k in range(4)])
