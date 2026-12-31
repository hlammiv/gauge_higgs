#!/usr/bin/env python3
"""Freezing line of the second-order action (heff2) from free energies per site: F_dis = -4 ln|H| + int_0^1 <S>_lam dlam (Gauss-Legendre, 10 points, hot starts); F_ord = S_cold - ln|H| - int_1^inf (<S>_lam - S_cold) dlam (cold starts; lam = 1, 1.2, 1.5, 2, 3; excitations die like exp(-c lam)).
jobs: heff2_line.py jobs L | heff2_line.py <stage dir> [group]"""
import sys, re, glob, numpy as np
from collections import defaultdict
x, w = np.polynomial.legendre.leggauss(10); x, w = (x+1)/2, w/2; C = (1, 1.2, 1.5, 2, 3); GR = sys.argv[2] if len(sys.argv) > 2 and sys.argv[1] != 'jobs' else 'S1080'; nH = int(GR[1:])
P = {3: {8: (4.6, 4.7), 6: (4.95, 5.15), 5: (5.15, 5.35), 4.5: (5.3, 5.55), 4: (5.5, 5.8), 3.5: (5.8, 6.4), 3.2: (6., 7.), 3: (6.2, 7.4)}, 2: {8: (4.6, 4.7), 6: (4.95, 5.15), 5: (5.15, 5.35), 4.5: (5.3, 5.6), 4: (5.6, 6.0), 3.5: (6.2, 7.), 3.2: (6.5, 7.5), 3: (6.5, 8.)}}
if sys.argv[1] == "jobs":
    L, n = int(sys.argv[2]), 0
    for o in P:
        for k in P[o]:
            for b in P[o][k]:
                for lam, st, th, ms in [(l, "hot", 60, 240) for l in x]+[(l, "cold", 40, 160) for l in C]:
                    n += 1; print(f"f{L}_S1080_o{o}_k{k}_b{b}_{st}_{lam:.4f}|1|HE_ORD={o} HE_ALPHA=1.90 HE_LAM={lam:.8f} HE_TS=60 build/heff2 S1080 {L} {k} {b} {st} {th} {ms} {7000+n}")
    sys.exit()
D = defaultdict(dict)
for f in glob.glob(f"{sys.argv[1]}/f*_{GR}_o*.out"):
    m = re.search(r"f(\d+)_S\d+_o(\d)_k([\d.]+)_b([\d.]+)_(\w+)_([\d.]+)\.out", f); t = open(f).read(); a = re.search(r"ACTION \S+ (\S+) (\S+)", t)
    if a: D[int(m[1]), int(m[2]), float(m[3]), float(m[4])][m[5], round(float(m[6]), 4)] = (float(a[1]), float(a[2]), [float(z.split()[2]) for z in t.split("\n") if z.startswith("TS")])
R = defaultdict(list); lo = lambda r: dict(zip((8, 6, 5, 4.5, 4, 3.5), ((4.5412, 4.6687), (4.7561, 5.1573), (4.9556, 5.7686), (5.1087, 6.344), (5.3341, 7.196), (5.7768, 8.536)))).get(r, ("--", "--"))
for (L, o, k, b), d in sorted(D.items()):
    if len(d) < 15: continue
    h = [d["hot", round(l, 4)] for l in x]; c = [d["cold", l] for l in C]; Fd = -4*np.log(nH)+sum(q*z[0] for q, z in zip(w, h)); e = sum((q*z[1])**2 for q, z in zip(w, h))**.5; s0 = c[-1][0]; y = np.array([z[0]-s0 for z in c])
    Fo = s0-np.log(nH)-np.trapezoid(y, C); R[L, o, k].append((b, Fd-Fo, e, h[-1][2], c[0][2][-1]))
for (L, o, k), v in sorted(R.items()):
    i = next((j for j in range(len(v)-1) if v[j][1]*v[j+1][1] <= 0), 0 if v[0][1] > 0 else len(v)-2)
    if len(v) < 2: continue
    (b0, f0, e0, *_), (b1, f1, e1, *_) = v[i], v[i+1]; bc = b0+(b1-b0)*f0/(f0-f1); g = (f1-f0)/(b1-b0); er = np.hypot(e0, e1)/2**.5/abs(g)
    print(f"L={L} form { {1: 'first  ', 2: 'strict ', 3: 'relaxed'}[o] } kappa {k:4g}: beta_c {bc:.3f}({er:.3f}){'' if b0 <= bc <= b1 else ' EXTRAPOLATED'} {'| first order %s, Higgs theory %s ' % lo(k) if GR == 'S1080' else ''}| F_dis-F_ord "+" ".join(f"b={z[0]}: {z[1]:+.3f}({z[2]:.3f})" for z in v)+" | plaquette sum hot at lam=.987: "+" ".join("/".join(f"{q:.2f}" for q in z[3]) for z in v)+" cold: "+" ".join(f"{z[4]:.2f}" for z in v))
# crystal starts (f4_*_crys_*): same formula as F_ord with the crystal's own S at large lam (lam = 3 taken as the limit; fluctuations beyond it are not included)
print("free energies per site: crystal - disordered, crystal - frozen vacuum; plaquette sum of the crystal run at lam = 1 (first/last quarter)")
for (L, o, k, b), d in sorted(D.items()):
    if ("crys", 1.0) not in d: continue
    c = [d["crys", l] for l in C if ("crys", l) in d]
    if len(c) < 5 or len([1 for q in d if q[0] == "hot"]) < 10: continue
    F = lambda c: c[-1][0]-np.log(nH)-np.trapezoid([z[0]-c[-1][0] for z in c], C); Fd = -4*np.log(nH)+sum(q*d["hot", round(l, 4)][0] for q, l in zip(w, x)); Fc = F(c); Fv = F([d["cold", l] for l in C])
    print(f"L={L} o{o} kappa {k:g} beta {b:g}: cry-dis {Fc-Fd:+.2f} cry-vac {Fc-Fv:+.2f} dis-vac {Fd-Fv:+.2f} | S(lam) "+" ".join("%.2f" % z[0] for z in c)+f" | a {c[0][2][0]:.2f} {c[0][2][-1]:.2f}, hot a(.987) {d['hot', .987][2][-1]:.2f}")
