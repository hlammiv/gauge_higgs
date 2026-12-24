#!/usr/bin/env python3
"""Search for the lowest-action configurations of S/b2 = r a - x (r = b1/b2) by slow cooling on small lattices. heff_ground.py jobs <group> <L> <sweeps> <seeds> <t0> <t1> r1 r2 ... | ana <group>
t = b2 rises from t0 to t1. ana: all end states (a, x), and which one is lowest as a function of r (the frozen state a = x = 0 included)."""
import sys, glob, re, numpy as np
m, g = sys.argv[1:3]; d = "stage25/gs"
if m == "jobs":
    L, sw, ns = map(int, sys.argv[3:6]); t0, t1 = sys.argv[6:8]
    for r in sys.argv[8:]:
        for s in range(1, ns+1): n = f"{g}_L{L}_r{r}_s{s}"; print(f"{n}|1|HE_B1={r} HE_B2=1 HE_RAMP={t0}:{t1} HE_STRUCT=1 HE_SAVE={d}/{n}.cfg build/heff {g} {L} 1 1 hot {sw} 50 {4000+s}")
    sys.exit()
P = []
for f in glob.glob(f"{d}/{g}_L*_r*_s*.out"):
    t = open(f).read()
    if "ms/sweep" not in t: continue
    v = [float(x) for x in next(l for l in t.split("\n") if re.match(r"-?\d", l)).split()]; r = float(re.search(r"_r([-\d.]+)_s", f)[1]); P.append((v[0], v[3], r, f.split("/")[-1][:-4], re.search(r"TRACES(.*)", t)[1][:75]))
P.append((0, 0, 0, "frozen", "")); rs = np.linspace(-2, 12, 1401); w = [min(P, key=lambda p: r*p[0]-p[1]) for r in rs]; i = 0
print(g, len(P)-1, "end states. Lowest state for r = b1/b2:")
while i < len(rs):
    j = i
    while j < len(rs) and w[j] is w[i]: j += 1
    print(f"  r {rs[i]:6.2f} .. {rs[j-1]:6.2f}: a {w[i][0]:.4f} x {w[i][1]:.4f} {w[i][3]} {w[i][4]}"); i = j
for r in sorted({p[2] for p in P[:-1]}): print(f"  r={r:g}:", " ".join(f"{a:.2f}/{x:.2f}" for a, x, q, *_ in sorted(P[:-1], key=lambda p: r*p[0]-p[1]) if q == r))
