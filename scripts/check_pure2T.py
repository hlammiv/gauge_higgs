#!/usr/bin/env python3
"""Independent numpy heatbath for pure 2T Wilson on 4^4 (own group table, no shared code) to test OM_PURE. check_pure2T.py beta start"""
import numpy as np, itertools, sys
b, st = float(sys.argv[1]), sys.argv[2]; rng = np.random.default_rng(5)
g = [np.eye(4)[i]*s for i in range(4) for s in (1, -1)] + [np.array(s)/2 for s in itertools.product((1, -1), repeat=4)]; g = np.array(g)
def mul(a, c):
    w, x, y, z = np.moveaxis(a, -1, 0); W, X, Y, Z = np.moveaxis(c, -1, 0)
    return np.stack([w*W-x*X-y*Y-z*Z, w*X+x*W+y*Z-z*Y, w*Y-x*Z+y*W+z*X, w*Z+x*Y-y*X+z*W], -1)
T = np.argmax(np.einsum('abi,ci->abc', mul(g[:, None], g[None]), g), -1); inv = np.argmax(T == 0, 1); tr = g[:, 0]
L = 4; U = np.zeros((4, L, L, L, L), int) if st == 'cold' else rng.integers(24, size=(4, L, L, L, L))
par = np.indices((L,)*4).sum(0) % 2; f = lambda a, m: np.roll(a, -1, m); bk = lambda a, m: np.roll(a, 1, m)
def sweep():
    for m in range(4):
        for p in (0, 1):
            lw = np.zeros((L,)*4+(24,))
            for n in range(4):
                if n == m: continue
                s1 = T[T[f(U[n], m), inv[f(U[m], n)]], inv[U[n]]]
                s2 = bk(T[T[inv[f(U[n], m)], inv[U[m]]], U[n]], n)
                for s in (s1, s2): lw += b*tr[np.moveaxis(T[:, s], 0, -1)]
            c = np.cumsum(np.exp(lw-lw.max(-1, keepdims=True)), -1); x = (rng.random((L,)*4)[..., None]*c[..., -1:] > c).sum(-1)
            U[m] = np.where(par == p, x, U[m])
def plaq(): return np.mean([tr[T[T[U[m], f(U[n], m)], inv[T[U[n], f(U[m], n)]]]].mean() for m in range(4) for n in range(m+1, 4)])
for _ in range(300): sweep()
v = []
for _ in range(4000): sweep(); v.append(plaq())
v = np.array(v); B = v[:4000].reshape(40, -1).mean(1); print(f"numpy beta={b} {st}: {v.mean():.5f} +- {B.std(ddof=1)/40**.5:.5f}")
