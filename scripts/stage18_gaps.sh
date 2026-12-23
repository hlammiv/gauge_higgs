#!/usr/bin/env bash
# job list for the measured gaps: every "NEEDS GAP" line of stage18_analyze.py, at the estimated beta_c and half way there
python3 scripts/stage18_analyze.py | python3 -c '
import re, sys
n = 0
for l in sys.stdin:
    m = re.match(r"(\w+) kappa=([\d.]+) .*beta\*=([\d.]+) .*beta_c=([\d.]+).*NEEDS GAP", l)
    if not m: continue
    g, k, s, b = m[1], m[2], float(m[3]), float(m[4])
    for x in ((s+b)/2, b):
        for t in ("hot", "cold"): n += 1; print(f"gap_{g}_L6_k{k}_b{x:.3f}_{t}|1|OM_FREE=1 OM_START={t} OM_WEV=50 build/orbit_mixed_su3 {g} 6 6 {k} 0 {x:.3f} 400 2000 {int(float(k)*1000)+int(x*1000)+(7 if t=="hot" else 8)}")'
