#!/usr/bin/env python3
"""Ordered states of the second-order action: slow cooling (action times .6 ... 8, stage47/c4_*) and crystal starts (x4_*), 4^4 S1080. The perfect frozen vacuum has S0 = -(beta^2 v^2/4) Tr Mh^2 (48 per site); lower S than S0 = artificial ordered state."""
import glob, re
D = {}
for f in glob.glob("stage47/c4_*.out"):
    o, k, b, r = re.search(r"_o(\d)_k([\d.]+)_b([\d.]+)_r(\d)", f).groups(); t = open(f).read(); A = re.findall(r"^ACTION (\S+) (\S+)", t, re.M)
    a = [l.split()[0] for l in t.split("\n") if l and l[0] not in "#TA"]
    if len(A) == 8: D.setdefault((o, float(k), float(b)), {})[r] = (float(A[2][1]), float(a[2]), float(A[-1][1]), float(a[-1]))
for (o, k, b), d in sorted(D.items()):
    s0 = 2.01387*(b/k)**2   # = (beta v)^2 48/4 * dG-dependent factor, checked with a cold start
    try: t = open(f"stage47/x4_S1080_o{o}_k{k:g}_b{b:g}.out").read(); x = float(re.search(r"^ACTION \S+ (\S+)", t, re.M)[1]); xa = [l.split()[0] for l in t.split("\n") if l and l[0] not in "#TA"][-1]
    except Exception: x, xa = float("nan"), "-"
    print({"2": "strict ", "3": "relaxed"}[o], f"k {k:g} b {b:g} | cooled S(lam 1) a -> S(lam 8) a:", " ; ".join("%.2f %.2f -> %.2f %.3f" % z for z in d.values()), f"| vacuum {s0:.2f} | crystal start S {x:.2f} a {xa}")
