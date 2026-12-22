#!/usr/bin/env python3
"""Independent numpy Metropolis for SU(2) + dynamical real spin-3 Higgs with f2=r kappa V2, 4^4: full 27-component tensors, SU(2) as 2x2 complex
matrices, no 2T jumps, no gauge fixing. Tests orbit_pot. check_pot.py beta kappa r seed nsweep"""
import numpy as np, sys
b, k, r, sd, ns = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]); g = np.random.default_rng(sd); L = 4; X = (L,)*4
sg = np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]]); par = np.indices(X).sum(0) % 2
su = lambda n: np.einsum('...,ij->...ij', n[..., 0], np.eye(2)) + 1j*np.einsum('...a,aij->...ij', n[..., 1:], sg)
nz = lambda x: x/np.sqrt((x**2).sum(-1, keepdims=True)); D = lambda u: np.conj(np.swapaxes(u, -1, -2)); f = lambda a, m: np.roll(a, -1, m); bk = lambda a, m: np.roll(a, 1, m)
R = lambda u: np.einsum('aij,...jk,bkl,...li->...ab', sg, u, sg, D(u), optimize=True).real/2
def rt(u, t): q = R(u); t = np.einsum('...ai,...ijk->...ajk', q, t); t = np.einsum('...bj,...ajk->...abk', q, t); return np.einsum('...ck,...abk->...abc', q, t)
ip = lambda s, t: (s*t).sum((-1, -2, -3))
def V2(t): M = np.einsum('...acd,...bcd->...ab', t, t); return 25/14*((M**2).sum((-1, -2)) - np.trace(M, axis1=-2, axis2=-1)**2/3)
B = []
for a in range(3):
    for c in range(a, 3):
        for d in range(c, 3):
            e = np.zeros((3,)*3)
            for p in ((a,c,d),(a,d,c),(c,a,d),(c,d,a),(d,a,c),(d,c,a)): e[p] = 1
            B.append(e.ravel())
B = np.array(B); tr = np.array([[np.trace(x.reshape(3,3,3)[:, :, c]) for c in range(3)] for x in B]); n = np.linalg.svd(tr.T)[2][3:]; B = np.linalg.qr((n@B).T)[0].T.reshape(7,3,3,3)
rn = lambda s: su(nz(np.concatenate([np.ones(X+(1,)), s*(2*g.random(X+(3,))-1)], -1)))
U = np.array([su(nz(g.normal(size=X+(4,)))) for _ in range(4)]); P = np.einsum('...i,iabc->...abc', nz(g.normal(size=X+(7,))), B); w, wf = .5, .5
out = []; T = lambda u, s: np.einsum('...ij,...ji->...', u, s).real/2
for t in range(ns):
    ac = []; af = []
    for m in range(4):
        for p in (0, 1):
            S = 0
            for n in range(4):
                if n != m: S = S + f(U[n], m)@D(f(U[m], n))@D(U[n]) + bk(D(f(U[n], m))@D(U[m])@U[n], n)
            y = f(P, m); en = lambda u: b*T(u, S) + 2*k*ip(P, rt(u, y))
            for _ in range(3):
                x = rn(w)@U[m]; ok = (np.log(g.random(X)) < en(x) - en(U[m])) & (par == p); ac.append(2*ok.mean()); U[m] = np.where(ok[..., None, None], x, U[m])
    for p in (0, 1):
        J = sum(rt(U[m], f(P, m)) + bk(rt(D(U[m]), P), m) for m in range(4)); en = lambda q: 2*k*ip(q, J) - r*k*V2(q)
        for _ in range(4):
            q = P + wf*np.einsum('...i,iabc->...abc', g.normal(size=X+(7,)), B); q /= np.sqrt(ip(q, q))[..., None, None, None]
            ok = (np.log(g.random(X)) < en(q) - en(P)) & (par == p); af.append(2*ok.mean()); P = np.where(ok[..., None, None, None], q, P)
    if t < ns//5: w *= 1.05 if np.mean(ac) > .5 else .95; wf *= 1.05 if np.mean(af) > .4 else .95; w = min(w, 3)
    else: out.append((np.mean([T(U[m]@f(U[n], m)@D(f(U[m], n))@D(U[n]), np.eye(2)).mean() for m in range(4) for n in range(m+1, 4)]), np.mean([ip(P, rt(U[m], f(P, m))).mean() for m in range(4)]), V2(P).mean()))
o = np.array(out); n = len(o)//20; e = o[:20*n].reshape(20, n, 3).mean(1)
print(f"numpy b={b} k={k} r={r}:", *(f"{x:.5f}({y:.5f})" for x, y in zip(o.mean(0), e.std(0, ddof=1)/20**.5)))
