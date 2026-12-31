#!/usr/bin/env python3
"""Freezing kappa of 2T, 2O, 2I at fixed beta from half_bisect.py (stage46/hb_*). Mean over seeds; error = scatter/sqrt(n) and half the mean final width in quadrature (rules: docs/stage46_plan.md B)."""
import glob, re, numpy as np
END = {"2T": (.5065, .0010), "2O": (.5125, .0025), "2I": (.5485, .0010)}
def points():
    D = {}
    for f in glob.glob("stage46/hb_*.out"):
        m = re.search(r"^RESULT (\w+) (\d+) (\S+) (\S+) (\S+) (\w)", open(f).read(), re.M)
        if m: D.setdefault((m[1], int(m[2]), float(m[3])), []).append((float(m[4]), float(m[5]), m[6]))
    return {k: (np.mean([x[0] for x in v]), np.hypot(np.std([x[0] for x in v], ddof=1)/len(v)**.5 if len(v) > 1 else 0, np.mean([x[1] for x in v])), len(v), "".join(sorted(set(x[2] for x in v)))) for k, v in D.items()}
if __name__ == "__main__":
    P = points(); print("group beta | 8^3x16 kappa_c (n) | 12^3x24 kappa_c (n) | difference | (kappa_c - end) beta")
    for g in END:
        for b in sorted({k[2] for k in P if k[0] == g}):
            a, c = P.get((g, 8, b)), P.get((g, 12, b)); s = lambda x: f"{x[0]:.4f}({x[1]:.4f}) n={x[2]} {x[3]}" if x else "--"; z = c or a
            print(f"{g} {b:8g} | {s(a)} | {s(c)} | " + (f"{c[0]-a[0]:+.4f}({np.hypot(a[1], c[1]):.4f})" if a and c else "--") + f" | {(z[0]-END[g][0])*b:.2f}")
