#!/usr/bin/env python3
"""Stage 9 job list (name|1|command): Wilson loops below the freezing line, and plain SU(2), SU(3) reference grids, all 12^4. Rules: docs/stage9_plan.md. Cost table goes to stderr."""
import sys
L2T = {3: 2.677, 4: 2.4806, 6: 2.3390, 8: 2.2844, 12: 2.2359, 20: 2.2013, 40: 2.1774, 80: 2.1658, "inf": 2.1547}      # measured lines
LS = {4: 7.2, 4.5: 6.3, 5: 5.769, 6: 5.157, 8: 4.669, 12: 4.388, 40: 4.130}                                            # 4, 4.5 extrapolated; no pure Sigma(1080) here
n = 0; cost = {}
def job(tag, cmd, sw, ms):
    global n
    n += 1; print(f"s9_{tag}|1|{cmd} {9000+n} 5"); k = tag.split("_")[0]; a, b, c = cost.get(k, (0, 0, 0)); h = sw*ms/3.6e6; cost[k] = a+1, b+h, max(c, h)
def su2(g, k, b, st, sd): job(f"{g if k else 'SU2'}_k{k}_b{b:.4f}_s{sd}", f"GRP={g} build/su2_loops_g {k} 12 {b:.4f} {st} 500 4000", 4500, 160 if g == "2I" else 65)
def su3(g, k, b, st, sd): job(f"{g}_k{k}_b{b:.4f}_s{sd}", f"build/su3_loops {g} {k} 12 {b:.4f} {st} 400 1200", 1600, 350 if g == "SU3" else 570)
for sd in (1, 2):
    for b in (4.0, 4.5, 5.0, 5.3, 5.5, 5.6, 5.7, 5.8, 5.9, 6.0, 6.2, 6.4, 6.7, 7.0): su3("SU3", 0, b, "cold", sd)
    for k, b in LS.items():
        for f in (.92, .97): su3("S1080", k, f*b, "hot", sd)
    for b in (1.8, 1.9, 2.0, 2.1, 2.2, 2.3, 2.4, 2.5, 2.6, 2.7, 2.8, 3.0): su2("2T", 0, b, "hot", sd)
    for k, b in L2T.items():
        for f in (.95, .98, .995): su2("2T", k, f*b, "hot", sd)
    for k in (3, 6, 12, 40, "inf"):
        for b in (2.2, 2.4, 2.6, 2.8): su2("2I", k, b, "hot", sd)
for k, (a, b, c) in cost.items(): print(f"{k:6s} {a:3d} jobs {b:5.1f} core-h, longest {c*60:.0f} min", file=sys.stderr)
print("total", n, "jobs", round(sum(x[1] for x in cost.values()), 1), "core-h (desktop speed)", file=sys.stderr)
