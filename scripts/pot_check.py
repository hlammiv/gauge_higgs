#!/usr/bin/env python3
"""Potential check inside the scaling region (docs/stage46_plan.md A, second half): stage46/v_*. 1. plaquette at the scaling point -> shift of beta; 2. shift of the freezing line from <V>; both fitted by a line in 1/r through zero."""
import glob, re, numpy as np
D = {}
for f in glob.glob("stage46/v_*.out"):
    m = re.match(r"stage46/v_(\w+?)_k[\d.]+_(lock|r(\d+))_b([\d.]+)_(\w+)_s\d\.out", f); t = open(f).read().split("\n")[1].split(); r = np.inf if m[2] == "lock" else float(m[3])
    if m[1] == "2T": p, e, V, eV = float(t[8]), float(t[9]), *((0, 0) if r == np.inf else (float(t[16]), max(float(t[17]), 5e-6)))
    else: p, e, V, eV = (float(t[8]), float(t[9]), 0, 0) if r == np.inf else (float(t[6]), float(t[7]), float(t[11]), float(t[12]))
    D.setdefault((m[1], r, float(m[4]), m[5]), []).append((p, e, V, eV))
def av(k, i):   # mean of the seeds, error: larger of the statistical one and the scatter
    v = np.array(D[k]); v = v[v[:, 1] < .003]; n = len(v); return v[:, i].mean(), max(np.sqrt((v[:, i+1]**2).sum())/n, v[:, i].std(ddof=1)/n**.5 if n > 1 else 0)
def lin(u, y, e): b = (u*y/e**2).sum()/(u*u/e**2).sum(); return b, (u*u/e**2).sum()**-.5, (((y-b*u)/e)**2).sum()
for g, k, bs, bc, h in (("2T", 4, 2.4, 2.4806, .05), ("S1080", 3.5, 6., 8.536, .1)):
    j = lambda r, b: (lambda A: (np.average([a[0] for a in A], weights=[a[1]**-2 for a in A]), max(sum(a[1]**-2 for a in A)**-.5, abs(A[0][0]-A[1][0])/2)))([av((g, r, b, s), 0) for s in ("hot", "cold")])
    hot = lambda b: av((g, np.inf, round(b, 4), "hot"), 0)[0]; sl = (hot(bs+h)-hot(bs-h))/2/h; P0 = j(np.inf, bs); R = sorted({a[1] for a in D if a[0] == g and a[1] < np.inf}); print(f"{g} kappa={k}: dP/dbeta {sl:.4f}, locked P({bs}) {P0[0]:.5f}({P0[1]:.5f})"); S, C = [], []
    for r in R:
        p = j(r, bs); S.append((1/r, (p[0]-P0[0])/sl, np.hypot(p[1], P0[1])/sl)); po, pd = av((g, r, bc, "cold"), 0), av((g, r, bc, "hot"), 0); sep = po[0]-pd[0]; s = ""
        if sep > .05: vo, vd = av((g, r, bc, "cold"), 2), av((g, r, bc, "hot"), 2); C.append((1/r, (vo[0]-vd[0])*r*r, np.hypot(vo[1], vd[1])*r*r)); s = f"r^2 dV {C[-1][1]:.3g}({C[-1][2]:.2g})"
        print(f"  r {r:6g} r kappa {r*k:6g} | scaling point dbeta {S[-1][1]:+.4f}({S[-1][2]:.4f}) = {100*S[-1][1]/bs:+.2f} % | phases at the line P {po[0]:.4f} / {pd[0]:.4f} {s if s else 'NOT separate'}")
    S, C = np.array(S), np.array(C); q = lin(*S.T); print(f"  scaling point: line in 1/r: {q[0]:.3g}({q[1]:.2g})/r, chi2 {q[2]:.1f}/{len(S)-1}"); w = C[:, 2]**-2; c, ec = (w*C[:, 1]).sum()/w.sum(), w.sum()**-.5; dE = 6*(j0 := av((g, np.inf, bc, "cold"), 0)[0]-av((g, np.inf, bc, "hot"), 0)[0])
    print(f"  line: r^2 dV constant {c:.3g}({ec:.2g}), chi2 {(((C[:, 1]-c)/C[:, 2])**2).sum():.1f}/{len(C)-1}; shift = {-k*c/dE:+.3g}({k*ec/dE:.2g})/r; " + ", ".join(f"r={1/u:g}: {-k*c/dE*u:+.4f} ({-100*k*c/dE*u/bc:+.2f} %)" for u in C[:, 0]))
