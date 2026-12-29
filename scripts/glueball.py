#!/usr/bin/env python3
"""Glueball masses from loopact OC_GLB runs: 0++ and 2++ (E). Nine operators (3 smearing levels x loops 1x1, 1x2, 2x2); 0++ with the average subtracted.
Best combination from C(0)^-1 C(1), restricted to directions of C(0) with relative weight > CUT; effective masses in cosh form, errors by jackknife over blocks with the combination fixed.
glueball.py <files>; same runs with several seeds: joined by + . Also prints sqrt(sigma) of the same runs and the ratios (jackknife, distance 1 and 2 for the mass, tension from distance 2)."""
import sys, numpy as np, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import torelon as T
from scipy.optimize import brentq
CUT = 1e-3; SKIP = int(os.environ.get("GB_SKIP", 0))   # blocks (of 20 per run) dropped at the start: slow groups still drift after a hot start
def load(fs):
    B, O = [], []
    for f in fs.split("+"):
        g = [l.split()[1:] for l in open(f) if l.startswith("GLB")]; o = [l.split()[2:] for l in open(f) if l.startswith("GLO")]
        a = np.array(g, float); n = int(a[:, 0].max())+1; B.append(a[:, 3:].reshape(n, -1, 2, 9, 9)[SKIP:]); O.append(np.array(o, float)[SKIP:])
    return np.concatenate(B), np.concatenate(O)
def corr(B, O, c):   # block-averaged correlators -> connected 9 x 9 matrices
    C = B[:, c]; C = (C+C.transpose(0, 2, 1))/2
    return C-np.outer(O, O) if c == 0 else C
def best(C):
    d = np.sqrt(np.diag(C[0])); A = C[0]/np.outer(d, d); w, U = np.linalg.eigh(A); k = w > CUT*w.max(); P = U[:, k]/np.sqrt(w[k])
    M = P.T@(C[1]/np.outer(d, d))@P; e, X = np.linalg.eigh((M+M.T)/2); return P@X[:, -1]/d
def eff(C, v, LT, tm=4):
    c = np.einsum("i,tij,j->t", v, C, v); o = []
    for t in range(min(tm, len(c)-1)):
        r = c[t]/c[t+1] if c[t+1] > 0 else np.nan
        try: o.append(brentq(lambda m: np.cosh(m*(LT/2-t))/np.cosh(m*(LT/2-t-1))-r, 1e-4, 9))
        except ValueError: o.append(np.nan)
    return np.array(o)
def analyse(f):
    g, L, LT, s, c, tb = T.load(f); B, O = load(f); tb = tb.reshape(-1, 20, *tb.shape[1:])[:, SKIP:].reshape(-1, *tb.shape[1:]) if SKIP and len(tb) % 20 == 0 else tb; n = len(B); out = {}
    jk = lambda x: (x.sum(0)-x)/(n-1); jB, jO = jk(B), jk(O)
    ok = len(tb) == n
    m, v = T.mass(tb.mean(0), LT); sg = np.sqrt(np.abs(T.sig(m[2], L))); nt = len(tb)
    js = np.array([np.sqrt(np.abs(T.sig(T.mass(x, LT, v)[0][2], L))) for x in (tb.sum(0)-tb)/(nt-1)]); err = lambda J: np.sqrt((len(J)-1)*np.mean((J-J.mean(0))**2, 0))
    out["sig"] = sg, err(js)
    for ch, nm in ((0, "0++"), (1, "2++")):
        C = corr(B.mean(0), O.mean(0), ch); w = best(C); e = eff(C, w, LT); J = np.array([eff(corr(jB[i], jO[i], ch), w, LT) for i in range(n)]); de = err(J); q = e/sg
        out[nm] = e, de, q, err(J/js[:, None]) if ok else q*np.hypot(de/e, out["sig"][1]/sg)
    return g, L, LT, s, n, out
if __name__ == "__main__":
    for f in sys.argv[1:]:
        g, L, LT, s, n, o = analyse(f); print(f"{g} {L}^3x{LT} s {s:g} blocks {n}  sqrt(sigma) %.4f(%.4f)" % o["sig"])
        for nm in ("0++", "2++"):
            e, de, q, dq = o[nm]; print("   "+nm+"  m(t) "+" ".join("%.3f(%.3f)" % x for x in zip(e, de))+"   m/sqrt(sigma) t=1 %.2f(%.2f) t=2 %.2f(%.2f)" % (q[1], dq[1], q[2], dq[2]))
