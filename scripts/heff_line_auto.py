#!/usr/bin/env python3
"""Freezing line of S_eff on 4^4 with automatic choice of b*: from large to small kappa, b* extrapolated from the points before and repeated until |beta_c - b*| < .03. Writes stage25/line/auto_<group>.txt. heff_line_auto.py <group> <beta_H> <slope c> <parallel>"""
import sys, os, re, subprocess; sys.path.insert(0, "scripts"); import heff_dis as h
g, bH, cs, par = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]; N, H, c0, g0 = h.par(g); d = "stage25/line"; os.makedirs(d, exist_ok=True); out = open(f"{d}/auto_{g}.txt", "w"); pts = [(0., bH)]
for f in (60, 30, 18, 12, 9, 7.5, 6.5, 5.8):
    k = f"{c0*f:.4g}"; e = 1/float(k)
    if len(pts) == 1: b = bH*(1+cs*e)
    else: (e1, b1), (e2, b2) = pts[-2:]; b = b2+(b2-b1)/(e2-e1)*(e-e2)*1.05
    for it in range(4):
        bs = f"{b:.4g}"; j = subprocess.run(["python3", "scripts/heff_betac.py", "jobs", g, "4", k, bs, "800" if N == 2 else "400", d], capture_output=True, text=True).stdout; fn = f"{d}/tmp_{g}.jobs"; open(fn, "w").write(j)
        subprocess.run(["bash", "stage25/xrun.sh", fn, d, par]); r = subprocess.run(["python3", "scripts/heff_betac.py", "ana", g, "4", k, bs, "800", d], capture_output=True, text=True).stdout; m = re.search(r"jump=(\S+) beta_c=(-?[\d.]+)\(([\d.]+)\)", r)
        if not m: out.write(f"kappa {k} b* {bs} failed\n"); out.flush(); sys.exit()
        J, bc = float(m[1]), float(m[2]); out.write(f"{'  ' if abs(bc-b) >= .03 else 'ok'} kappa {k} b* {bs} beta_c {bc} jump {J}\n"); out.flush()
        if J < .25: out.write("jump gone: end of the line or frozen phase not stable\n"); out.flush(); sys.exit()
        if abs(bc-b) < .03: break
        b = max(b-.25, min(b+.25, bc))
    pts.append((e, bc))
