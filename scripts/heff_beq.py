#!/usr/bin/env python3
"""Equivalent plain SU(N) coupling from chi(2,2) and chi(2,3), 12^4, all groups: heff_beq.py files... (SU(3) table includes beta 7.5-10 from stage24_su3)"""
import glob, sys, re, numpy as np
def chi(W, r, t): return -np.log(W[..., r-1, t-1]*W[..., r-2, t-2]/W[..., r-1, t-2]/W[..., r-2, t-1])
def ref(N):
    R = {}
    for f in glob.glob(f"stage9*/s9_SU{N}_k0_b*.out")+(glob.glob("stage24_su3/s9_SU3*.out") if N == 3 else []):
        b = float(re.search(r"_b([\d.]+)_s", f)[1]); w = {(int(t[1]), int(t[2])): np.array(t[3:], float) for t in (l.split() for l in open(f)) if t and t[0] == "full"}
        if len(w) < 6: continue
        W = np.array([[w[min(r, q)+1, max(r, q)+1].mean() for q in range(3)] for r in range(3)]); R.setdefault(b, []).append(W)
    B = np.array(sorted(R)); return B, {c: np.array([chi(np.mean(R[b], 0), *c) for b in B]) for c in ((2, 2), (2, 3))}
T = {N: ref(N) for N in (2, 3)}
def beq(f):
    s = open(f).read(); g = re.search(r"group=(\S+)", s)
    if not g or "LOOP 9" not in s: return None
    N = 2 if g[1][0] == "2" else 3; W = np.array([l.split()[2:] for l in s.split("\n") if l.startswith("LOOP")], float).reshape(-1, 3, 3).mean(0); m = re.search(r"kappa=(\S+) beta=(\S+)", s); B, C = T[N]; o = []
    for c in ((2, 2), (2, 3)): v = chi(W, *c); x = C[c]; ok = B >= (4.4 if N == 3 else 0); o.append(float(np.interp(-v, -x[ok], B[ok])) if v == v and v > 0 else float("nan"))
    return g[1], float(m[1]), float(m[2]), o[0], o[1]
if __name__ == "__main__":
    for r in sorted(filter(None, map(beq, sys.argv[1:]))): print("%s kappa %g beta %g b_eq %.2f %.2f diff %+.2f" % (*r, r[4]-r[3]))
