#!/usr/bin/env python3
"""Equivalent plain SU(3) coupling of S_eff from chi(2,2) and chi(2,3) of the h links (rough: reference 12^4, ours 8^4). heff_loops.py files..."""
import glob, sys, re, numpy as np
def chi(W, r, t): return -np.log(W[..., r-1, t-1]*(W[..., r-2, t-2] if r > 1 and t > 1 else 1)/W[..., r-1, t-2]/W[..., r-2, t-1])
def jk(W, r, t): J = np.array([chi(np.delete(W, i, 0).mean(0), r, t) for i in range(len(W))]); return chi(W.mean(0), r, t), np.sqrt((len(W)-1)*J.var())
ref = {}
for f in glob.glob("stage9*/s9_SU3_k0_b*.out"):
    b = float(re.search(r"_b([\d.]+)_s", f)[1]); w = {(int(t[1]), int(t[2])): np.array(t[3:], float) for t in (l.split() for l in open(f)) if t and t[0] == "full"}; W = np.zeros((40, 3, 3))
    for r in range(3):
        for q in range(3): W[:, r, q] = w[min(r, q)+1, max(r, q)+1]
    ref.setdefault(b, []).append(W)
B = np.array(sorted(ref)); T = {c: np.array([jk(np.concatenate(ref[b]), *c) for b in B]) for c in ((2, 2), (2, 3))}
print("plain SU(3) chi22:", " ".join(f"{b:g}:{x[0]:.3f}" for b, x in zip(B, T[2, 2])))
for f in sys.argv[1:]:
    s = open(f).read()
    if "LOOP 9" not in s: continue
    W = np.array([l.split()[2:] for l in s.split("\n") if l.startswith("LOOP")], float).reshape(-1, 3, 3); m = re.search(r"kappa=(\S+) beta=(\S+)", s); o = []
    for c in ((2, 2), (2, 3)):
        v, e = jk(W, *c); x = T[c][:, 0]; ok = np.isfinite(x) & (B >= 4.4); bb = np.interp(-v, -x[ok], B[ok]); eb = abs(np.interp(-v-e, -x[ok], B[ok])-np.interp(-v+e, -x[ok], B[ok]))/2; o.append(f"chi{c[0]}{c[1]}={v:.3f}({e:.3f}) b_eq={bb:.2f}({eb:.2f})")
    print("kappa", m[1], "beta", m[2], "a first/last", s.split("\n")[2].split()[0], "W11 %.3f/%.3f" % (W[0, 0, 0], W[-1, 0, 0]), " | ".join(o))
