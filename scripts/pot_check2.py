#!/usr/bin/env python3
"""Sigma(360x3): shift of the freezing line with the full potential V + s(1 - Re I3) (stage46/w_*, docs/stage46_plan.md, correction of 12-31); replaces the S1080 line part of pot_check.py. Scaling point: v_* and w_* runs together, reference error treated as common."""
import glob, re, numpy as np
D = {}
for f in glob.glob("stage46/[vw]_S1080_*.out"):
    if not __import__("os").path.exists(f[:-3]+"done"): continue
    m = re.match(r"stage46/([vw])_S1080_k([\d.]+)_(lock|r(\d+))_b([\d.]+)_(\w+)_s\d", f); t = open(f).read().split("\n")[1].split(); r = np.inf if m[3] == "lock" else float(m[4]); p = (float(t[8]), float(t[9])) if r == np.inf else (float(t[6]), float(t[7]))
    D.setdefault((float(m[2]), r, float(m[5]), m[6]), []).append((*p, *((float(t[17]), float(t[18])) if m[1] == "w" and r < np.inf else (np.nan, np.nan))))
def av(k, i):
    v = np.array(D[k]); v = v[~np.isnan(v[:, i])]; n = len(v); return v[:, i].mean(), max(np.sqrt((v[:, i+1]**2).sum())/n, v[:, i].std(ddof=1)/n**.5 if n > 1 else 0)
def lin(u, y, C): W = np.linalg.inv(C); s = 1/(u@W@u); b = s*(u@W@y); return b, s**.5, (y-b*u)@W@(y-b*u)
for k, b, R in ((3.5, 8.536, (500, 1000, 3000, 6000)), (12, 4.388, (50, 100, 200))):
    y, e, dP = [], [], []
    for r in R: o, d, po, pd = (*(av((k, r, b, s), 2) for s in ("cold", "hot")), *(av((k, r, b, s), 0)[0] for s in ("cold", "hot"))); y.append(r*r*(o[0]-d[0])); e.append(r*r*np.hypot(o[1], d[1])); dP.append(po-pd)
    y, e = np.array(y), np.array(e); c, s, x = lin(np.ones(len(y)), y, np.diag(e**2)); f = -k/6/dP[-1]
    print(f"kappa={k} beta={b}: r^2 dPot " + "  ".join(f"r={r}: {a:.3g}({q:.2g})" for r, a, q in zip(R, y, e)) + f" | constant {c:.3g}({s:.2g}) chi2 {x:.1f}/{len(y)-1}\n   shift of beta_c, constant: " + ", ".join(f"r={r}: {f*c/r:+.4f}({abs(f)*s/r:.4f}) = {100*f*c/r/b:+.2f} %" for r in R))
    if len(y) > 2:
        A = np.vander(1/np.array(R, float), 2, increasing=True)/e[:, None]; V = np.linalg.inv(A.T@A); q = V@A.T@(y/e); g = lambda r: np.array([1/r, .5/r**2]); print(f"   straight line in 1/r: chi2 {((A@q-y/e)**2).sum():.1f}/{len(y)-2}; " + ", ".join(f"r={r}: {f*g(r)@q:+.4f}({abs(f)*(g(r)@V@g(r))**.5:.4f}) = {100*f*g(r)@q/b:+.2f} %" for r in R))
j = lambda r, b: [np.concatenate([np.array(D[3.5, r, b, s])[:, i] for s in ("hot", "cold") if (3.5, r, b, s) in D]) for i in (0, 1)]
def m(r, b): p, e = j(r, b); n = len(p); return p.mean(), max((e**2).sum()**.5/n, p.std(ddof=1)/n**.5), n
sl = (m(np.inf, 6.1)[0]-m(np.inf, 5.9)[0])/.2; P0 = m(np.inf, 6.); R = sorted({a[1] for a in D if a[0] == 3.5 and a[2] == 6. and a[1] < np.inf}); v = [m(r, 6.) for r in R]; y = np.array([a[0]-P0[0] for a in v])/sl; C = (np.diag([a[1]**2 for a in v])+P0[1]**2)/sl**2
print(f"scaling point beta=6: locked P {P0[0]:.5f}({P0[1]:.5f}) n={P0[2]}; shift of beta " + "  ".join(f"r={r:g}: {a:+.4f}({q:.4f}) = {100*a/6:+.2f} %" for r, a, q in zip(R, y, np.diag(C)**.5)) + "\n   line in 1/r: %.2f(%.2f)/r chi2 %.1f/%d" % (*lin(1/np.array(R), y, C), len(y)-1))
