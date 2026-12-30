#!/usr/bin/env python3
"""glueball_chain.py <base> <skip> [parts, default p1,p2]: glueball fits with the jackknife over independent runs (<base>_r<i>_<part>.out averaged per run), so that memory longer than a block is in the errors.
glueball_chain.py "<glob>,<glob>" <skip> files : every finished file is one independent run.
skip = number of blocks of 20 dropped at the start of part p1. Also prints the ratio of these errors to those from blocks (C(2), 2nd smearing level)."""
import sys, glob, re, numpy as np; sys.path.insert(0, "scripts"); import glueball as G, torelon as T; from glueball_fit import one
G.SKIP = 0; base, k = sys.argv[1], int(sys.argv[2]); parts = (sys.argv[3] if len(sys.argv) > 3 else "p1,p2").split(","); R = []
files = parts == ["files"]
if files:
    for f in sorted(f for q in base.split(",") for f in glob.glob(q) if glob.glob(f[:-4]+".done")): g, L, LT, s, c, tb = T.load(f); B, O = G.load(f); R.append([B[k:], O[k:], tb[k:]])
for r in [] if files else sorted({re.search(r"_[rx](\d+)_", f)[1] for f in glob.glob(base+"_[rx]*_p1.out")}, key=int):
    b, o, t = [], [], []
    for p in parts:
        f = glob.glob(f"{base}_[rx]{r}_{p}.out")[0]; g, L, LT, s, c, tb = T.load(f); B, O = G.load(f); q = k if p == "p1" else 0; b.append(B[q:]); o.append(O[q:]); t.append(tb[q:])
    R.append([np.concatenate(x) for x in (b, o, t)])
n = len(R); w = np.array([len(x[0]) for x in R], float); av = lambda i: np.array([x[i].mean(0) for x in R]); X = [av(i) for i in range(3)]
al = lambda i: np.concatenate([x[i] for x in R]); tot = [np.tensordot(w, x, 1)/w.sum() for x in X]; jk = [np.array([(w.sum()*tot[i]-w[a]*X[i][a])/(w.sum()-w[a]) for a in range(n)]) for i in range(3)]
err = lambda j: np.sqrt((n-1)*np.mean((j-j.mean(0))**2, 0)); a = al(2)[:, 2, 1, 1]; print(base, "parts", ",".join(parts), "skip", k, "runs", n, "blocks", int(w.sum()), "error between runs / between blocks (torelon t=2): %.2f" % (X[2][:, 2, 1, 1].std(ddof=1)/np.sqrt(n)/(a.std(ddof=1)/np.sqrt(len(a)))))
m, v = T.mass(tot[2], LT); sig = lambda m: np.sqrt(abs(T.sig(m[2], L))); sg = sig(m); js = np.array([sig(T.mass(x, LT, v)[0]) for x in jk[2]]); print("  sqrt(sigma) d2 %.4f(%.4f)" % (sg, err(js)))
al_, ao = al(0), al(1); N = len(al_)
for ch, nm in ((0, "0++"), (1, "2++")):
    C = G.corr(tot[0], tot[1], ch); u = G.best(C); pr = lambda C: np.einsum("i,tij,j->t", u, C, u); c0 = pr(C)[0]; c = pr(C)/c0; J = np.array([pr(G.corr(jk[0][i], jk[1][i], ch)) for i in range(n)])/c0
    me = G.eff(C, u, LT, 5); Je = np.array([G.eff(G.corr(jk[0][i], jk[1][i], ch), u, LT, 5) for i in range(n)]); e = err(Je/js[:, None]); q = []
    Bj = np.array([pr(G.corr((al_.sum(0)-al_[i])/(N-1), (ao.sum(0)-ao[i])/(N-1), ch)) for i in range(N)])/c0; S = (N-1)*np.cov(Bj.T, bias=True); d = np.maximum(err(J)/np.sqrt(np.diag(S)), 1); S = S*np.outer(d, d)   # correlations in t from blocks, size from runs
    for a, b in ((1, 4), (2, 4), (2, 6), (3, 5)):
        t = np.arange(a, b+1); W = np.linalg.cholesky(np.linalg.inv(S[np.ix_(t, t)])).T; M, x2 = one(c[t], W, t, LT); j = np.array([one(z[t], W, t, LT)[0] for z in J]); q.append("t%d-%d %.2f(%.2f) %.1f/%d" % (a, b, M/sg, err(j/js), x2, b-a-1))
    print("  ", nm, "eff", " ".join("%.2f(%.2f)" % z for z in zip(me/sg, e)), "|", " | ".join(q))
