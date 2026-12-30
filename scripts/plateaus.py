#!/usr/bin/env python3
"""plateaus.py [point names]: effective masses / sqrt(sigma) of every point of continuum_points.PTS and correlated one-state fits C(tmin)..C(tmax) for tmin = 1..5 -> stage43/plateaus.json. Errors: larger of jackknife over runs and blocks. Groups of ~20 blocks as jackknife units if there are many."""
import sys, json, os, glob, numpy as np; sys.path.insert(0, "scripts"); import continuum_points as c, glueball as G, torelon as T; from glueball_fit import one; from concurrent.futures import ProcessPoolExecutor; from scipy.stats import chi2 as X2
G.SKIP = 0
c.PTS["2T|coarse"] = [("stage43/G_2T_12_0.98_x*_p*.out", 0)]
for s in ("0.8843", "0.9009"): c.PTS[f"S648p|14_{s}"] = [(f"stage41/T_S648p_14_{s}_r*.out", 6)]
def point(a):
    n, v = a; L, LT = c.LTof(v); R = c.runs(v); Y = lambda r, i: np.tensordot(r[3], r[i], 1); S = [sum(Y(r, i) for r in R) for i in range(3)]; N = sum(r[3].sum() for r in R); nb = sum(len(r[3]) for r in R); M = [s/N for s in S]; m, tv = T.mass(M[0], LT); sg = lambda t: np.sqrt(abs(T.sig(T.mass(t, LT, tv)[0][2], L)))
    J1 = [[(S[i]-Y(r, i))/(N-r[3].sum()) for i in range(3)] for r in R]; X = [np.concatenate([r[i] for r in R]) for i in range(4)]; q = max(1, nb//300); g = nb//q; J2 = [[(S[i]-Y([x[k*q:(k+1)*q] for x in X], i))/(N-X[3][k*q:(k+1)*q].sum()) for i in range(3)] for k in range(g)]
    s0 = sg(M[0]); o = dict(L=int(L), runs=len(R), blocks=int(nb)); er = lambda j: np.sqrt((len(j)-1)*np.mean((j-j.mean(0))**2, 0)); s1, s2 = (np.array([sg(x[0]) for x in J]) for J in (J1, J2)); o["sq"] = [s0, max(er(s1), er(s2))]
    for k, nm in ((0, "0++"), (1, "2++")):
        C = G.corr(M[1], M[2], k); u = G.best(C); pr = lambda x: np.einsum("i,tij,j->t", u, G.corr(x[1], x[2], k), u); c0 = pr(M); K = min(7, len(c0)); c1, c2 = (np.array([pr(x) for x in J]) for J in (J1, J2)); nz = c0[0]; e1, e2 = er(c1), er(c2); cov = (g-1)*np.cov(c2.T, bias=True); f = np.maximum(e1/e2, 1); cov = cov*np.outer(f, f)/nz**2; c0, c1, c2 = c0/nz, c1/nz, c2/nz
        ef = lambda x: G.eff(G.corr(x[1], x[2], k), u, LT, 6); me = ef(M); j1, j2 = np.array([ef(x) for x in J1]), np.array([ef(x) for x in J2]); e = np.maximum(er(j1/s1[:, None]), er(j2/s2[:, None])); o[nm] = dict(eff=[[float(a), float(b)] for a, b in zip(me/s0, e)], fits={})
        sn = c0/np.sqrt(np.diag(cov)); tm = max([t for t in range(1, K) if sn[1:t+1].min() > 3]+[3]); o[nm]["tmax"] = int(tm)
        for a in range(1, 6):
            if tm-a < 1: continue
            t = np.arange(a, tm+1); W = np.linalg.cholesky(np.linalg.inv(cov[np.ix_(t, t)])).T; f0, x2 = one(c0[t], W, t, LT); z = [np.array([one(x[t], W, t, LT)[0] for x in y])/s for y, s in ((c1, s1), (c2, s2))]; nd = tm-a-1; o[nm]["fits"][a] = [f0/s0, float(max(er(z[0]), er(z[1]))), float(x2), nd, float(X2.sf(x2, nd)) if nd else 1.]
    return n, o
if __name__ == "__main__":
    P = {n: v for n, v in c.PTS.items() if not sys.argv[1:] or n.split("|")[0] in sys.argv[1:]}; fn = "stage43/plateaus.json"; out = json.load(open(fn)) if os.path.exists(fn) and sys.argv[1:] else {}
    with ProcessPoolExecutor(8) as ex:
        for n, o in ex.map(point, P.items()):
            out[n] = o; print(f"{n} L {o['L']} blocks {o['blocks']} a√σ {o['sq'][0]:.4f}({o['sq'][1]:.4f}) L√σ {o['L']*o['sq'][0]:.2f}")
            for nm in ("0++", "2++"): d = o[nm]; print("  ", nm, "eff", " ".join("%.2f(%.2f)" % tuple(x) for x in d["eff"]), "| tmax", d["tmax"], " ".join("%s:%.2f(%.2f)p%.2f" % (a, *f[:2], f[4]) for a, f in d["fits"].items()), flush=True)
    json.dump(out, open(fn, "w"), indent=1)
