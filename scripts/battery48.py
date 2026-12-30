#!/usr/bin/env python3
"""battery48.py <a,b,c for 18^4> <a,b,c for the new finest lattice>: 2T, 2O, 2I glueballs, chains in parts (scripts/chain.sh). (1) 3 x the present 40 runs more at the present three spacings (420k useful sweeps per point at 12^4, 14^4, 504k at 18^4), (2) a fourth spacing: 2O, 2I beta 2.6 on 24^4, 500k sweeps, 2T coarser (user), s = .98 on 12^4 as its other 12^4 point.
Lists p48_<group>_{old,new}.jobs, longest chains first. Thermalisation 2300 to 4500 sweeps, so no blocks need to be dropped later (GB_SKIP=0 for stage43)."""
import sys
c2T = open("stage30/FINAL_2T.txt").read().strip(); s18, sf = sys.argv[1:3]; ms = {("2O", 12): .106, ("2O", 14): .222, ("2O", 18): .581, ("2O", 24): 2.0, ("2I", 12): .131, ("2I", 14): .271, ("2I", 18): .72, ("2I", 24): 2.5, ("2T", 12): .43, ("2T", 14): .75, ("2T", 18): 1.69, ("2T", 20): 2.6}
P = {"2O": (("12", 2.37), ("14", 2.42), ("18", 2.5), ("24", 2.6)), "2I": (("12", 2.37), ("14", 2.43), ("18", 2.51), ("24", 2.6)), "2T": (("12", 1.03), ("14", 1.1), ("18", 1.24), ("12", 0.98))}
#      L: chains, parts, sweeps per part, therm, smearing
Q = {12: (21, 4, 5000, 2300, "4,12,25"), 14: (21, 4, 5000, 2300, "5,14,30"), 18: (28, 3, 6000, 3300, s18), 20: (40, 5, 2500, 4500, sf), 24: (40, 5, 2500, 4500, sf)}
for g, pts in P.items():
    for part, sel in (("old", pts[:3][::-1]), ("new", pts[3:])):
        o = []; h = 0
        for L, s in sel:
            n, k, m, th, tn = Q[int(L)]; h += n*(th+k*m)*ms[g, int(L)]/3600; hc = (th+k*m)*ms[g, int(L)]/3600
            for r in range(1, n+1): nm = f"G_{g}_{L}_{s}_x{r}"; o.append(f"{nm}|1|bash scripts/chain.sh {nm} {g} {L} {c2T if g == '2T' else 1} {s} {th} {m} {k} {600+r} {tn}")
            print(f"  {g} {L}^4 {s}: {n} chains of {hc:.1f} h")
        open(f"p48_{g}_{part}.jobs", "w").write("\n".join(o)+"\n"); print(g, part, len(o), "chains, %.0f core hours" % h)
