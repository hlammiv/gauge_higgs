#!/usr/bin/env python3
"""glueball_trange.py <label=globs> ...: m/sqrt(sigma) from correlated one-state fits over t ranges, combination of operators optimised between t0 = 0 and 1 (usual) and t0 = 1 and 2; finished runs, first 6 of 20 blocks dropped."""
import sys, glob, numpy as np; sys.path.insert(0, "scripts"); import glueball as G, torelon as T; from glueball_fit import one; G.SKIP = 6
from concurrent.futures import ProcessPoolExecutor
def run(a):
    l, p = a.split("="); fs = "+".join(f for q in p.split(",") for f in sorted(glob.glob(q)) if glob.glob(f[:-4]+".done")); g, L, LT, s, cc, tb = T.load(fs); B, O = G.load(fs); n = len(B); tb = tb.reshape(-1, 20, *tb.shape[1:])[:, 6:].reshape(-1, *tb.shape[1:]); jk = lambda x: (x.sum(0)-x)/(n-1); jB, jO, jT = jk(B), jk(O), jk(tb); err = lambda J: np.sqrt((n-1)*np.mean((J-J.mean(0))**2, 0)); o = []
    m, v = T.mass(tb.mean(0), LT); sg = np.sqrt(abs(T.sig(m[2], L))); js = np.array([np.sqrt(abs(T.sig(T.mass(x, LT, v)[0][2], L))) for x in jT]); o.append(f"{l} sqrt(sigma) {sg:.4f}({err(js):.4f})")
    for k, nm in ((0, "0++"), (1, "2++")):
        C = G.corr(B.mean(0), O.mean(0), k); w = G.best(C); pr = lambda C: np.einsum("i,tij,j->t", w, C, w); c0 = pr(C)[0]; c = pr(C)/c0; J = np.array([pr(G.corr(jB[i], jO[i], k)) for i in range(n)])/c0; S = (n-1)*np.cov(J.T, bias=True); q = []
        for a, b in ((1, 2), (1, 4), (1, 6), (2, 4), (2, 6), (3, 5)):
            t = np.arange(a, b+1); W = np.linalg.cholesky(np.linalg.inv(S[np.ix_(t, t)])).T; M, x2 = one(c[t], W, t, LT); j = np.array([one(z[t], W, t, LT)[0] for z in J]); q.append("t%d-%d %.2f(%.2f) %.1f/%d" % (a, b, M/sg, err(j/js), x2, b-a-1))
        o.append(f"   {nm} C(1) {c[1]:.3f} C(2) {c[2]:.3f}  overlap A = C(1)^2/C(2) {c[1]**2/c[2]:.3f} | "+" | ".join(q))
    return "\n".join(o)
if __name__ == "__main__":
    with ProcessPoolExecutor(3) as ex:
        for r in ex.map(run, sys.argv[1:]): print(r, flush=True)
