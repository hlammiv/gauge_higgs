#!/usr/bin/env python3
"""Second cooling: start from the lowest state found so far at each r, hold near melting (t0 grid), cool slowly. heff_refine.py <group> <round> <sweeps> r1 r2 ... > jobs. Results are read by heff_ground.py ana (same directory)."""
import sys, glob, re
g, rd, sw = sys.argv[1:4]; d = "stage25/gs"; P = []
for f in glob.glob(f"{d}/{g}_L4_r*_s*.out"):
    t = open(f).read()
    if "ms/sweep" in t: v = [float(x) for x in next(l for l in t.split("\n") if re.match(r"-?\d", l)).split()]; P.append((v[0], v[3], f[:-4]))
T0 = [.6, .7, .8, .95, 1.15] if g[0] == "2" else [1.7, 2, 2.3, 2.7, 3.2]
for r in sys.argv[4:]:
    a, x, c = min(P, key=lambda p: float(r)*p[0]-p[1])
    for i, t in enumerate(T0): n = f"{g}_L4_r{r}_s{rd}{i}"; print(f"{n}|1|HE_B1={r} HE_B2=1 HE_RAMP={t}:{2*t:g} HE_STRUCT=1 HE_SAVE={d}/{n}.cfg build/heff {g} 4 1 1 {c}.cfg {sw} 50 {5000+i}")
