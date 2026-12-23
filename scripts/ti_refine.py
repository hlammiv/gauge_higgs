#!/usr/bin/env python3
"""Amendment to docs/stage7_rules.md: remove the constant-gap approximation. ti_refine.py <outfile of ti_betac.py> <sweeps> [threads=6]
Solves int_{beta*}^{beta_c} gap(b) db = gap(beta*) (b1-beta*) =: R, b1 = first estimate; gap measured at b1 and halfway, quadratic through three points."""
import re, sys, os, subprocess, numpy as np
from concurrent.futures import ThreadPoolExecutor
t = open(sys.argv[1]).read(); m = re.search(r"(\S+) L=(\d+) kappa=(\S+) .*DeltaE=([\d.]+)  beta_c=([\d.]+)\(([\d.]+)\)", t); g, L, k = m[1], m[2], float(m[3]); D, b1, e = map(float, m.group(4, 5, 6))
bs = float(sys.argv[4]) if len(sys.argv) > 4 else {5: 5.5, 6: 5.2, 8: 4.7, 12: 4.4}.get(int(k), 4.2); nt = int(sys.argv[3]) if len(sys.argv) > 3 else 6; h = b1-bs
def run(a):
    b, st, sd = a; r = subprocess.run(["nice", "-n", "19", "build/orbit_mixed_su3" if g[0] == "S" else "build/orbit_mixed_w", g, L, L, f"{k}", "0", f"{b:.8f}", "400", sys.argv[2], str(sd)], env=dict(os.environ, OM_FREE="1", OM_START=st, OMP_NUM_THREADS="1"), capture_output=True, text=True).stdout.split("\n")[1].split(); return 6*(1-float(r[8])), 6*float(r[9])
if abs(h) <= .02: print(f"{g} L={L} kappa={k:g} beta_c={b1:.5f}({e:.5f}) unchanged"); sys.exit()
J = [(bs+f*h, s, 7000+i) for i, (f, s) in enumerate([(.5, "hot"), (.5, "cold"), (1, "hot"), (1, "cold")])]
with ThreadPoolExecutor(nt) as p: r = np.array(list(p.map(run, J)))
G = [D, r[0, 0]-r[1, 0], r[2, 0]-r[3, 0]]; q = np.polyfit([0, .5, 1], G, 2); P = np.polyint(q); ro = np.roots(np.r_[P[:3], P[3]-D]); y = min((z.real for z in ro if abs(z.imag) < 1e-9), key=lambda z: abs(z-1))
print(f"{g} L={L} kappa={k:g} beta_c={bs+y*h:.5f}({e*D/G[2]:.5f}) first {b1:.5f} gaps {G[0]:.4f} {G[1]:.4f} {G[2]:.4f}  a_dis {r[0,0]:.4f} {r[2,0]:.4f} a_ord {r[1,0]:.4f} {r[3,0]:.4f}")
