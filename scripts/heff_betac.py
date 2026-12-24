#!/usr/bin/env python3
"""beta_c of S_eff at fixed kappa from free energies; each phase has its own path from an exactly known point:
  disordered: F = int_0^b* dS/dbeta (hot starts, fixed kappa; F(beta=0) = 0).   frozen: F = 3 ln|H| - int_b*^inf a (pure group, cold) + int_0^(1/kappa) dS/deps (cold, fixed beta = b*).
  beta_c = b* + (F_ord - F_dis)/(jump of dS/dbeta at b*).   heff_betac.py jobs|run|ana <group> <L> <kappa> <b*> <meas> [dir=stage22/line]"""
import sys, os, re, subprocess, numpy as np
from concurrent.futures import ThreadPoolExecutor
mode, g, L, k, bs, ms = sys.argv[1:7]; d = sys.argv[7] if len(sys.argv) > 7 else "stage22/line"; H = {"2T": 24, "2O": 48, "2I": 120, "S108": 108, "S216": 216, "S648": 648, "S1080": 1080}[g]; ke, b0 = 1/float(k), float(bs); nh, nc, np_ = 32, 12, 8
x = lambda n, a, b: (lambda q: ((b-a)*(q[0]+1)/2+a, q[1]*(b-a)/2))(np.polynomial.legendre.leggauss(n)); xb, wb = x(nh, 0, b0); xe, we = x(nc, 0, ke); xp, wp = x(np_, b0, b0+5)
T = [(k, v, "hot", "dis%02d" % i) for i, v in enumerate(xb)]+[("%.10g" % (1/v), b0, "cold", "ord%02d" % i) for i, v in enumerate(xe)]+[("inf", v, "cold", "pur%02d" % i) for i, v in enumerate(xp)]+[(k, b0, "hot", "jmphot"), (k, b0, "cold", "jmpcold")]
name = lambda t: f"{g}_L{L}_k{k}_b{bs}_{t[3]}"; cmd = lambda t, i: f"build/heff {g} {L} {t[0]} {t[1]:.10g} {t[2]} {int(ms)//4} {ms} {100*int(L)+i}"
if mode == "jobs": [print(f"{name(t)}|1|{cmd(t, i)}") for i, t in enumerate(T)]; sys.exit()
if mode == "run":
    os.makedirs(d, exist_ok=True)
    with ThreadPoolExecutor(12) as p: list(p.map(lambda a: subprocess.run(f"nice -n 19 {cmd(a[1], a[0])} > {d}/{name(a[1])}.out", shell=True), enumerate(T)))
R = {t[3]: [float(v) for v in open(f"{d}/{name(t)}.out").read().split("\n")[2].split()] for t in T}
S = lambda tag, w, c: (sum(w[i]*R[f"{tag}{i:02d}"][c] for i in range(len(w))), sum((w[i]*R[f"{tag}{i:02d}"][c+1])**2 for i in range(len(w)))**.5)
(Fd, ed), (dE, eE), (tail, et) = S("dis", wb, 5), S("ord", we, 7), S("pur", wp, 0); Fo = 3*np.log(H)-tail+dE; J = R["jmphot"][5]-R["jmpcold"][5]; e = np.sqrt(ed**2+eE**2+et**2)
print(f"{g} L={L} kappa={k} b*={bs}: F_dis={Fd:.4f}({ed:.4f}) F_ord={Fo:.4f}({np.hypot(eE, et):.4f}) jump={J:.4f} beta_c={b0+(Fo-Fd)/J:.4f}({e/abs(J):.4f})")
print("  a_dis", " ".join(f"{R['dis%02d' % i][0]:.2f}" for i in range(nh)), "| a_ord", " ".join(f"{R['ord%02d' % i][0]:.2f}" for i in range(nc)), "| a at b*", R["jmphot"][0], R["jmpcold"][0])
