#!/usr/bin/env python3
"""O(1/kappa) effective H action of the orbit-locked model and the slope c of beta_c(kappa) = beta_H (1 + c/kappa + ...) it predicts, from PURE-H runs only.
U_l = h_l exp(i w.T), <w_a w_b> = delta dG/(2 kappa C2) (W is even in w, so no other term is of this order):
  S_eff = beta (1 - C_F dG/(kappa C2)) sum_p (1 - Re Tr U_p/N) - beta^2 dG/(4 kappa C2) X,   X = sum_l sum_a [ (1/N) Im Tr(T_a U_l Staple_l) ]^2
  c = C_F dG/C2 + beta_H dG/(4 C2) (x_dis - x_ord)/(a_dis - a_ord)      (x, a per site).   eff_action_slope.py <group> <L> <sweeps> <seed>"""
import numpy as np, sys
g, L, sw, sd = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); R = np.random.default_rng(sd)
order, C2, bH, cm = {"2T": (24, 12, 2.15463, .401), "2O": (48, 20, 3.18583, .397), "2I": (120, 42, 5.66143, .395), "S108": (108, 8, 2.5623, 1.576), "S216": (216, 12, 2.97771, 1.083), "S648": (648, 15, 3.68879, .959), "S1080": (1080, 18, 4.04128, .812)}[g]
N = 3 if g[0] == "S" else 2; dG = N*N-1; CF = dG/(2*N)
def q(a, b, c, d): return np.array([[a+1j*d, c+1j*b], [-c+1j*b, a-1j*d]])
w = np.exp(2j*np.pi/3); C, E = np.diag([1, w, w*w]), np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]], complex); V = np.array([[1, 1, 1], [1, w, w*w], [1, w*w, w]])/(3**.5*1j); X = np.array([[1, 1, w*w], [1, w, w], [w, 1, w]])/(3**.5*1j)
e = np.exp(4j*np.pi/9); D = np.diag([e, e, e*w]); mp, mm = (-1+5**.5)/2, (-1-5**.5)/2; p = (1+5**.5)/2
gen = {"2T": [q(.5, .5, .5, .5), q(0, 1, 0, 0)], "2O": [q(.5, .5, .5, .5), q(.5**.5, .5**.5, 0, 0)], "2I": [q(.5, .5, .5, .5), q(p/2, 1/(2*p), .5, 0)], "S108": [C, E, V], "S216": [C, E, V, X], "S648": [C, E, V, D],
       "S1080": [C, E, np.diag([-1, 1, -1]).astype(complex)*1, .5*np.array([[-1, mm, mp], [mm, mp, -1], [mp, -1, mm]], complex), -np.array([[1, 0, 0], [0, 0, w], [0, w*w, 0]])][0 if False else 1:]}[g]
H = [np.eye(N, dtype=complex)]; seen = {tuple((H[0].ravel().view(float)*1e4).round().astype(int)+0)}
for h in H:
    for s in gen:
        y = h@s; k = tuple((np.ascontiguousarray(y).ravel().view(float)*1e4).round().astype(int)+0)
        if k not in seen: seen.add(k); H.append(y)
    assert len(H) <= 1080, "group does not close"
H = np.array(H); assert len(H) == order, len(H); HF = np.concatenate([H.transpose(0, 2, 1).real.reshape(order, -1), -H.transpose(0, 2, 1).imag.reshape(order, -1)], 1)
dg = lambda a: a.conj().swapaxes(-1, -2); par = np.indices((L,)*4).sum(0) % 2
def staple(U, m):
    S = 0; f = lambda a, n: np.roll(a, -1, n); b = lambda a, n: np.roll(a, 1, n)
    for n in range(4):
        if n != m: S = S+f(U[n], m)@dg(f(U[m], n))@dg(U[n])+b(dg(f(U[n], m))@dg(U[m])@U[n], n)
    return S
def meas(U):
    a = x = 0
    for m in range(4):
        G = U[m]@staple(U, m); a += (6-np.trace(G, axis1=-2, axis2=-1).real/N).mean(); A = (G-dg(G))/2j; t = np.trace(A, axis1=-2, axis2=-1).real/N; x += (.5*((np.abs(A)**2).sum((-1, -2))-N*t**2)).mean()/N**2
    return a/4, x
out = []
for st in ("hot", "cold"):
    U = [H[R.integers(order, size=(L,)*4)] if st == "hot" else np.broadcast_to(H[0], (L,)*4+(N, N)).copy() for _ in range(4)]; r = []
    for t in range(sw):
        for m in range(4):
            for q0 in (0, 1):
                M = par == q0; S = staple(U, m)[M]; z = np.concatenate([S.real.reshape(len(S), -1), S.imag.reshape(len(S), -1)], 1)@HF.T*bH/N; z += R.gumbel(size=z.shape); U[m][M] = H[z.argmax(1)]
        if t >= sw//5: r.append(meas(U))
    r = np.array(r); B = np.array([b.mean(0) for b in np.array_split(r, 10)]); out.append((r.mean(0), B.std(0, ddof=1)/10**.5, B[0], B[-1]))
(d, ed, d0, d1), (o, eo, _, _) = out; c0 = CF*dG/C2; k = bH*dG/(4*C2)*(d[1]-o[1])/(d[0]-o[0]); ek = k*np.hypot(np.hypot(ed[1], eo[1])/(d[1]-o[1]), np.hypot(ed[0], eo[0])/(d[0]-o[0]))
print(f"{g} L={L} a_dis={d[0]:.4f}({ed[0]:.4f}) [first/last tenth {d0[0]:.3f} {d1[0]:.3f}] a_ord={o[0]:.4f} x_dis={d[1]:.4f}({ed[1]:.4f}) x_ord={o[1]:.4f} | beta rescaling {c0:.4f} + staple^2 term {k:.4f}({ek:.4f}) = {c0+k:.4f}  measured {cm}")
