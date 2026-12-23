#!/usr/bin/env python3
"""Phase-diagram runs (docs/phase_diagram_plan.md). phase_analyze.py <prefix pd|pi> <dirs>
spin: Binder table; ramp: jump = largest single step of plaquette on each branch, line = midpoint, error = half hot-cold interval (at least half a step); poly: |P|(L)."""
import glob, re, sys, numpy as np
from collections import defaultdict
pre, dirs = sys.argv[1], sys.argv[2:]; F = {}
for d in dirs:
    for f in glob.glob(f"{d}/{pre}_*.out"):
        if not glob.glob(glob.escape(f[:-4]) + '.done'): continue
        a = [l.split() for l in open(f) if l.strip() and l[0] != '#']
        try: F[f.split('/')[-1][:-4]] = np.array([[float(x) for x in r] for r in a])
        except ValueError: F[f.split('/')[-1][:-4]] = a
S = defaultdict(dict)
for n, a in F.items():
    m = re.match(pre + r"_spin_L(\d+)_k([\d.]+)_(\w+)", n)
    if m and len(a[-1]) >= 8: r = np.array(a[-1][:8], float); S[float(m[2])][int(m[1]), m[3]] = r
if S:
    cols = sorted({c for v in S.values() for c in v}); print("SPIN  kappa  E / |M| / U4 per", cols)
    for k in sorted(S): print(f"{k:.3f}", "  ".join(f"{S[k][c][1]:.4f} {S[k][c][4]:.3f} {S[k][c][6]:.3f}" if c in S[k] else "-"*18 for c in cols))
J = defaultdict(dict)
for n, a in F.items():
    m = re.match(pre + r"_ramp_L(\d+)_b([\d.]+)_(\w+)", n)
    if m:
        a = a[np.argsort(a[:, 1])]; d = np.diff(a[:, 2]); i = d.argmax(); J[int(m[1]), float(m[2])][m[3]] = ((a[i, 1]+a[i+1, 1])/2, d[i], a[i, 2], a[i+1, 2], (a[1, 1]-a[0, 1])/2, len(a))
if J: print("RAMP  L beta | cold: kappa step | hot: kappa step | line err | plaquette below/above (hot)")
for (L, b), v in sorted(J.items()):
    if len(v) < 2: print(L, b, "one branch only", v); continue
    c, h = v["cold"], v["hot"]; print(f"{L:2d} {b:5.1f} | {c[0]:.3f} {c[1]:.4f} | {h[0]:.3f} {h[1]:.4f} | {(c[0]+h[0])/2:.3f} {max(abs(c[0]-h[0])/2, h[4]):.3f} | {h[2]:.3f} {h[3]:.3f}")
P = defaultdict(dict)
for n, a in F.items():
    m = re.match(pre + r"_poly_L(\d+)_k([\d.]+)_(.*)", n)
    if m: P[float(m[2]), m[3]][int(m[1])] = (a[-1][0], a[-1][9], a[-1][10], a[-1][2])
if P: print("POLY  kappa tag beta | |P|(err) per L | plaq")
for (k, t), v in sorted(P.items()): print(f"{k:4g} {t:6s} {next(iter(v.values()))[0]:.3f} | " + "  ".join(f"L{L}:{x[1]:.4f}({x[2]:.4f})" for L, x in sorted(v.items())), f"| {v[max(v)][3]:.3f}")
