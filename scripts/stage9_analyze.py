#!/usr/bin/env python3
"""Equivalent plain-SU(N) coupling from Wilson loops. stage9_analyze.py <dirs...>. Rules: docs/stage9_plan.md"""
import glob, re, sys, numpy as np
D = {}
for d in sys.argv[1:]:
    for f in sorted(glob.glob(d + "/s9_*.out")):
        m = re.search(r"s9_(\w+?)_k([\w.]+)_b([\d.]+)_s", f); w = {}
        for l in open(f):
            t = l.split()
            if t and t[0] == "full": w[int(t[1]), int(t[2])] = np.array(t[3:], float)
        if w: D.setdefault((m[1], m[2], float(m[3])), []).append(w)
chi = lambda r, t: lambda g: -np.log(max(1e-12, g(r, t)*g(r-1, t-1))/max(1e-12, g(r, t-1)*g(r-1, t)) if r < t else max(1e-12, g(r, r)*g(r-1, r-1))/g(r-1, r)**2)
OBS = {"W11": lambda g: g(1, 1), "W22": lambda g: g(2, 2), "W33": lambda g: g(3, 3), "chi22": chi(2, 2), "chi23": chi(2, 3), "chi33": chi(3, 3)}
def val(ds, ob):   # jackknife over 20 double bins per seed; the seed scatter is added when larger
    c = lambda r, t: np.concatenate([d[r, t].reshape(20, 2).mean(1) for d in ds]); n = len(c(1, 1)); J = np.array([OBS[ob](lambda *a: np.delete(c(*a), i).mean()) for i in range(n)]); e = np.sqrt((n-1)*J.var())
    s = [OBS[ob](lambda *a: d[a].mean()) for d in ds]; return OBS[ob](lambda *a: c(*a).mean()), max(e, np.std(s, ddof=1)/len(s)**.5 if len(s) > 1 else 0)
R = {}
for N in ("SU2", "SU3"):
    b = sorted(k[2] for k in D if k[0] == N)
    for ob in OBS: R[N, ob] = np.array([(x, *val(D[N, "0", x], ob)) for x in b])
print("group kappa beta |", " | ".join(f"b_eq {o}" for o in OBS), "| b_eq (chi22) - beta")
for (g, k, b), ds in sorted(D.items(), key=lambda t: (t[0][0], float(t[0][1]), t[0][2])):
    if g in ("SU2", "SU3"): continue
    out = []
    for ob in OBS:
        r = R["SU3" if g[0] == "S" else "SU2", ob]; y, e = val(ds, ob)
        if len(r) < 2: out.append((np.nan, np.nan)); continue
        x, ry = r[:, 0], r[:, 1]; s = np.sign(ry[-1]-ry[0]); h = np.flatnonzero(s*(ry[:-1]-y)*(ry[1:]-y)*s <= 0)
        if len(h) != 1 or not np.isfinite(e): out.append((np.nan, np.nan)); continue       # outside the reference grid, or lost in noise
        i = h[0]; q = (y-ry[i])/(ry[i+1]-ry[i]); sl = (ry[i+1]-ry[i])/(x[i+1]-x[i]); j = np.argsort(abs(x-(x[i]+q*(x[i+1]-x[i]))))[:4]; j = np.sort(j)
        P = np.poly1d(np.polyfit(x[j]-x[i], ry[j], min(3, len(j)-1))); rt = [z.real+x[i] for z in (P-y).roots if abs(z.imag) < 1e-9 and -.02 <= z.real <= x[i+1]-x[i]+.02]
        bq = rt[0] if len(rt) == 1 else x[i]+q*(x[i+1]-x[i]); out.append((bq, np.sqrt(e**2+((1-q)*r[i, 2])**2+(q*r[i+1, 2])**2)/abs(sl)))
    W = "  FROZEN?" if val(ds, "W22")[0] > .6 else ""; print(f"{g:6s} {k:>4s} {b:.4f} |", " | ".join("    --     " if np.isnan(a) else f"{a:.3f}({c:.3f})" for a, c in out), f"| {out[3][0]-b:+.3f}({out[3][1]:.3f}){W}")
