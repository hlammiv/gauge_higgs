#!/usr/bin/env python3
"""Correlated fits to the projected 2T glueball correlators over ranges of t, effective masses -> glueball_2T_meff.png, numbers to stage35/fit_2T.npz. Combination fixed from C(0), C(1); first 6 of 20 blocks dropped; covariance and errors by jackknife."""
import glob, re, sys, numpy as np; sys.path.insert(0, "scripts"); import glueball as G, torelon as T; from scipy.optimize import least_squares
G.SKIP = 6; ch = lambda m, t, LT: np.cosh(m*(LT/2-t))/np.cosh(m*LT/2)
def one(c, W, t, LT):
    f = lambda p: W@(np.exp(p[0])*ch(np.exp(p[1]), t, LT)-c); r = least_squares(f, [np.log(max(c[0], 1e-3))+.8*t[0], np.log(.9)], method="lm", max_nfev=300); return np.exp(r.x[1]), 2*r.cost
def two(c, W, t, LT, x0):   # masses m, m + d, amplitudes free positive
    f = lambda p: W@(np.exp(p[0])*ch(np.exp(p[1]), t, LT)+np.exp(p[2])*ch(np.exp(p[1])+np.exp(p[3]), t, LT)-c); r = least_squares(f, x0, method="lm", max_nfev=600); return np.exp(r.x[1]), 2*r.cost, r.x
if __name__ == "__main__":
    out = {}
    for p in sorted(set(re.sub(r"_r\d+\.out", "", f) for f in glob.glob("stage35/G_2T_*.out")))+["stage38/G_2T_18_1.24"]:
        fs = "+".join(sorted(glob.glob(p+"_r*.out"))); g, L, LT, s, cc, tb = T.load(fs); B, O = G.load(fs); n = len(B); tb = tb.reshape(-1, 20, *tb.shape[1:])[:, 6:].reshape(-1, *tb.shape[1:]); jk = lambda x: (x.sum(0)-x)/(n-1); jB, jO, jT = jk(B), jk(O), jk(tb); err = lambda J: np.sqrt((n-1)*np.mean((J-J.mean(0))**2, 0))
        m, v = T.mass(tb.mean(0), LT); sg = np.sqrt(abs(T.sig(m[2], L))); js = np.array([np.sqrt(abs(T.sig(T.mass(x, LT, v)[0][2], L))) for x in jT]); print(f"{p} blocks {n} sqrt(sigma) {sg:.4f}({err(js):.4f})")
        for k, nm in ((0, "0++"), (1, "2++")):
            C = G.corr(B.mean(0), O.mean(0), k); w = G.best(C); pr = lambda C: np.einsum("i,tij,j->t", w, C, w); c0 = pr(C)[0]; c = pr(C)/c0; J = np.array([pr(G.corr(jB[i], jO[i], k)) for i in range(n)])/c0; e = err(J); me = G.eff(C, w, LT, 6)
            Je = np.array([G.eff(G.corr(jB[i], jO[i], k), w, LT, 6) for i in range(n)]); print(" ", nm, "C(t)", " ".join("%.4f(%.4f)" % x for x in zip(c, e))); print("     m_eff/sqrt(sigma)", " ".join("%.2f(%.2f)" % (a/sg, err(b/js)) for a, b in zip(me, Je.T))); S = (n-1)*np.cov(J.T, bias=True); R = {}
            for a, b in ((1, 2), (1, 3), (1, 4), (1, 5), (1, 6), (2, 3), (2, 4), (2, 6), (3, 5)):
                t = np.arange(a, b+1); W = np.linalg.cholesky(np.linalg.inv(S[np.ix_(t, t)])).T; M, x2 = one(c[t], W, t, LT); j = np.array([one(q[t], W, t, LT)[0] for q in J]); R[a, b] = (M/sg, err(j/js), x2); print("     one state t %d-%d: %.2f(%.2f) chi2 %.1f/%d" % (a, b, *R[a, b], b-a-1))
            t = np.arange(0, 7); W = np.linalg.cholesky(np.linalg.inv(S[np.ix_(t, t)]+1e-10*np.eye(7))).T; best = min((two(c, W, t, LT, [np.log(.85), np.log(q*sg), np.log(.15), np.log(d)]) for q in (3, 3.8, 5) for d in (.4, 1, 2)), key=lambda z: z[1]); j = np.array([two(q, W, t, LT, best[2])[0] for q in J])
            print("     two states t 0-6: %.2f(%.2f) chi2 %.1f/3  second state %.2f, weight %.2f" % (best[0]/sg, err(j/js), best[1], (best[0]+np.exp(best[2][3]))/sg, np.exp(best[2][2]))); R[0, 6] = (best[0]/sg, err(j/js), best[1])
            out[f"{L}{nm}"] = np.array([sg, LT]), me/sg, np.array([err(b/js) for b in Je.T]), R
    np.save("stage35/fit_2T.npy", out, allow_pickle=True)
