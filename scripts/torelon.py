#!/usr/bin/env python3
"""String tension from loopact OC_TOR runs. Best combination of the smearing levels from C(0)^-1 C(1); effective masses m(t) = ln c(t)/c(t+1) (cosh form), errors from 20 blocks. sigma from m L = ... : m = sigma L - pi/(3 L) (closed string, D = 4).
torelon.py <files> ; same runs with several seeds: joined by + ."""
import sys, re, numpy as np
from scipy.optimize import brentq
LOST = [0]   # blocks dropped: runs before the fix of proj (singular smearing sums) contain NaN or huge numbers
def load(fs):
    LOST[0] = 0
    B = []
    for f in fs.split("+"):
        t = open(f).read(); T = np.array([l.split()[1:] for l in t.split("\n") if l.startswith("TOR")], float); n = int(T[:, 0].max())+1; b = T[:, 2:].reshape(n, -1, 3, 3); d = np.array([np.diag(x[0]) for x in b]); ok = np.isfinite(b).all((1, 2, 3)); ok &= (np.where(np.isfinite(d), d, np.inf) < 3*np.median(d[ok], 0)).all(1); LOST[0] += n-ok.sum(); B.append(b[ok])
    m = re.search(r"group=(\S+) L=(\S+) kappa=0 r=0 beta=(\S+) c=(\S+)", t); L, *q = m[2].split("x"); return m[1], int(L), int(q[0]) if q else int(L), float(m[3]) if m[4] != "1" or 1 else 0, m[4], np.concatenate(B)
def mass(C, LT, v=None):
    C = (C+C.transpose(0, 2, 1))/2; d = np.sqrt(np.diag(C[0])); C = C/np.outer(d, d)
    if v is None: w, V = np.linalg.eig(np.linalg.solve(C[0], C[1])); v = V[:, w.real.argmax()].real
    c = np.einsum("i,tij,j->t", v, C, v); o = []
    for t in range(min(5, len(c)-1)):
        r = c[t]/c[t+1]; h = lambda m: np.cosh(m*(LT/2-t))/np.cosh(m*(LT/2-t-1))-r
        try: o.append(brentq(h, 1e-4, 8))
        except ValueError: o.append(np.nan)
    return np.array(o), v
def sig(m, L): return (m+np.pi/(3*L))/L
if __name__ == "__main__":
    for f in sys.argv[1:]:
        g, L, LT, s, c, B = load(f); n = len(B); m, v = mass(B.mean(0), LT); J = np.array([mass((B.sum(0)-b)/(n-1), LT, v)[0] for b in B]); e = np.sqrt((n-1)*np.mean((J-J.mean(0))**2, 0)); S = np.sqrt(np.abs(sig(m, L))); eS = e/L/2/S
        print(f"{g} {L}^3x{LT} s {s:g}  m(t) "+" ".join(f"{a:.3f}({b:.3f})" for a, b in zip(m, e))+"  sqrt(sigma) from t=1 %.4f(%.4f), t=2 %.4f(%.4f)" % (S[1], eS[1], S[2], eS[2])+f"  blocks {n} dropped {LOST[0]}")
