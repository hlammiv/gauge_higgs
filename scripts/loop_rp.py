#!/usr/bin/env python3
"""Reflection positivity (planes through sites) of a loop action. Only the 1x2 rectangle with its long side in time crosses such a plane; it is Tr(A B^+) with A above and B below, so
w(g) = exp(sum_f c_f fn_f(g)) must be a positive definite function on the group: eigenvalues of w(g h^-1) >= 0 (sufficient, any other couplings).  loop_rp.py <group> <20 couplings> [scale]"""
import sys, numpy as np; sys.path.insert(0, "scripts"); from hfit import elements
def table(g):
    i, E = elements(g); E = E[i]; n = {"S108": 108, "S216": 216, "S648": 648, "S1080": 1080}[g]
    if len(E)*3 == n: E = np.concatenate([E*np.exp(2j*np.pi*z/3) for z in range(3)])
    assert len(E) == n, (len(E), n); return np.einsum("aij,bij->ab", E, E.conj())/3
def lam(T, c):
    x, y = T.real, T.imag; w = np.exp(c[0]*x+c[1]*x*x+c[2]*y*y+c[3]*x**3+c[4]*(x > .9999)); e = np.linalg.eigvalsh((w+w.T)/2)/len(T); return e
if __name__ == "__main__":
    c = np.array(sys.argv[2].split(","), float)*float(sys.argv[3] if len(sys.argv) > 3 else 1); e = lam(table(sys.argv[1]), c[5:10]); u, n = np.unique(e.round(6), return_counts=True)
    print("rectangle", c[5:10], "min/max eigenvalue %.4f" % (e.min()/e.max()), "POSITIVE" if e.min() > -1e-10 else "NOT positive"); print("  ", " ".join(f"{a:.4g}(x{b})" for a, b in zip(u, n)))
