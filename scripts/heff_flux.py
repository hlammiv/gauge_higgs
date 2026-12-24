#!/usr/bin/env python3
"""Flux-rich state of 2O, 2I (stage26/f_*.out): per (group, L, kappa), a and x from hot and crystal starts, first and last history block, susceptibility of x, largest structure factor of Re Tr P at the corner momenta (Smax; crystal: Smax/V fixed; no order: Smax fixed as L grows)."""
import glob, re, collections
R = collections.defaultdict(dict)
for f in glob.glob("stage26/f_*.out"):
    g, L, k, b, s = re.match(r".*f_(\w+)_L(\d+)_k([\d.]+)_b([\d.]+)_(\w+)\.out", f).groups(); t = open(f).read()
    if "STAGREavg" not in t: continue
    v = [float(x) for x in next(l for l in t.split("\n") if re.match(r"\d", l)).split()]; ts = [[float(y) for y in l.split()[2:]] for l in t.split("\n") if l.startswith("TS")]
    S = max(float(x) for x in re.search(r"STAGREmax (.*)", t)[1].split()); R[g, float(k), int(L)][float(b), s] = (v[0], v[3], v[4], v[2], ts[0][1], ts[-1][1], float(re.search(r"SUSC \S+ (\S+)", t)[1]), S)
for (g, k, L), d in sorted(R.items()):
    print(f"{g} kappa {k:g} L={L}\n    beta start     a       x (err)     tau   x first -> last   chi_x    Smax  Smax/V")
    for (b, s), (a, x, e, tau, x0, x1, c, S) in sorted(d.items()): print(f"  {b:6.3f} {s:4s} {a:7.4f} {x:8.4f}({e:.4f}) {tau:6.1f} {x0:7.2f} -> {x1:6.2f} {c:8.1f} {S:7.1f} {S/L**4:.4f}")
