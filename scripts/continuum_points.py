#!/usr/bin/env python3
"""All glueball points for the continuum plots -> stage43/continuum_points.json. Per point: a sqrt(sigma) (distance 2); 0++, 2++ in units of sqrt(sigma) from C(1)/C(2) and from a fit to C(2)..C(6).
Each file (or joined parts of one run) is one independent run; error = larger of the jackknife over runs and over blocks of 200-400 sweeps. Only finished files (or ones recovered from memory, stage40 S1080 p2)."""
import sys, glob, json, re, os, numpy as np; sys.path.insert(0, "scripts"); import glueball as G, torelon as T; from glueball_fit import one
from concurrent.futures import ProcessPoolExecutor
G.SKIP = 0
def P(*a): return [(q, k) for q, k in a]
PTS = {}
for g, w in (("2T", ((12, "1.03"), (14, "1.1"), (18, "1.24"))), ("2O", ((12, "2.37"), (14, "2.42"), (18, "2.5"))), ("2I", ((12, "2.37"), (14, "2.43"), (18, "2.51")))):
    for L, s in w: PTS[f"{g}|{L}"] = [(f"stage{d}/G_{g}_{L}_{s}_r*.out", 6) for d in (35, 38, 42)]+[(f"stage43/G_{g}_{L}_{s}_x*_p*.out", 0)]
PTS["2O|big box"] = [("stage43/G_2O_18_2.42_x*_p*.out", 0)]
for L, s, k in ((12, "0.95", 10), (12, "0.98", 10), (14, "1.02", 10)): PTS[f"S108|{s}"] = [(f"stage{d}/G_S108_{L}_{s}_r*.out", k) for d in (35, 42)]
for g, w in (("S216p", ("14_0.9864", "14_1.0171", "18_1.1008", "18_1.144")), ("S1080p", ("14_0.8753", "14_0.89", "18_0.9259", "18_0.9418"))):
    for s in w: PTS[f"{g}|{s}"] = [(f"stage41/T_{g}_{s}_r*.out", 6)]
for s in ("14_0.95", "14_0.98", "18_1.06", "18_1.09"): PTS[f"S216|{s}"] = [(f"stage37/T_S216n_{s}_r*.out", 6)]
for g, w in (("S648", ("12_1.03", "14_1.17")), ("S1080", ("12_1.008", "14_1.036"))):
    for s in w: PTS[f"{g}|{s}"] = [(f"stage35/G_{g}_{s}_r*.out", 6)]
PTS["S648|16_1.3"] = "stage40/G_S648_16_1.3"; PTS["S1080|18_1.087"] = "stage40/G_S1080_18_1.087"
def campaign(least=60, chains=4):   # two-box campaign (stage44/points.txt): points with enough finished blocks after the drop
    o = {}
    for l in open("stage44/points.txt") if os.path.exists("stage44/points.txt") else ():
        m = re.match(r"G_((\S+?)_\S+) .*drop_sweeps (\d+)", l)
        if not m: continue
        q = [(f"stage44/G_{m[1]}_x*_p*.out", -int(m[3]))]; h = {}
        for f in glob.glob(q[0][0]):
            if os.path.exists(f[:-4]+".done"): c = f.rsplit("_p", 1)[0]; h[c] = h.get(c, 0)+sweeps(f)*20
        b = [max(0, n-int(m[3])) for n in h.values()]
        if sum(x > 0 for x in b) >= chains and sum(b) >= 250*least: o[f"{m[2]}|{m[1].split('_', 1)[1]}"] = q
    return o
def sweeps(f): return int(re.search(r" meas=(\d+)", open(f).read(2000))[1])/20   # sweeps per block
def runs(v):
    """[t, B, O, weight per block (its sweeps)] per independent run; parts _p1, _p2, ... of a chain _x<i> are joined (up to the first missing one). (glob, k): first k blocks of a run dropped; (glob, -n): first n sweeps of a chain dropped."""
    R = []
    if isinstance(v, str):
        for r in range(1, 21):
            x = [(T.load(f)[5][k:], *(z[k:] for z in G.load(f))) for f, k in ((f"{v}_r{r}_p1.out", 6), (f"{v}_r{r}_p2.out", 0))]; x = [np.concatenate(z) for z in zip(*x)]; R.append(x+[np.ones(len(x[0]))])
    else:
        for q, k in v:
            H = {}
            for f in sorted(glob.glob(q)):
                m = re.match(r"(.*_x\d+)_p(\d+)\.out$", f)
                if os.path.exists(f[:-4]+".done"): H.setdefault(m[1] if m else f, {})[int(m[2]) if m else 1] = f
            for h in H.values():
                a = []; p = 1; n = 0
                while p in h:
                    f = h[p]; s = sweeps(f); t = T.load(f)[5]; B, O = G.load(f); i = max(0, int(np.ceil((-k-n)/s-1e-9))) if k < 0 else (k if p == 1 else 0); n += 20*s; p += 1
                    if len(t) == len(B) and i < len(t): a.append((t[i:], B[i:], O[i:], np.full(len(t)-i, s)))
                if a: R.append([np.concatenate(z) for z in zip(*a)])
        m = np.mean(np.concatenate([r[3] for r in R])) if R else 1
        for r in R: r[3] = r[3]/m
    return R
def LTof(v): f = v+"_r1_p1.out" if isinstance(v, str) else next(f for q, _ in v for f in glob.glob(q) if os.path.exists(f[:-4]+".done")); return T.load(f)[1:3]
def point(a):
    n, v = a; L, LT = LTof(v); R = runs(v); X = [np.concatenate([r[i] for r in R]) for i in range(3)]; w = np.array([len(r[0]) for r in R]); own = np.repeat(np.arange(len(R)), w); N = len(own); S = [x.sum(0) for x in X]
    runj = [[(S[i]-R[r][i].sum(0))/(N-w[r]) for i in range(3)] for r in range(len(R))]; blkj = [[(S[i]-X[i][b])/(N-1) for i in range(3)] for b in range(N)]; M = [s/N for s in S]; m, tv = T.mass(M[0], LT); sg = lambda t: np.sqrt(abs(T.sig(T.mass(t, LT, tv)[0][2], L)))
    us = {}; cov = {}
    for c in (0, 1): C = G.corr(M[1], M[2], c); u = us[c] = G.best(C); pr = lambda C: np.einsum("i,tij,j->t", u, C, u); us[c, 0] = pr(C)[0]; J = np.array([pr(G.corr(b[1], b[2], c)) for b in blkj])/us[c, 0]; cov[c] = (N-1)*np.cov(J.T, bias=True)
    def ev(M):
        s = sg(M[0]); o = [s]
        for c in (0, 1):
            C = G.corr(M[1], M[2], c); t = np.arange(2, min(6, LT//2)+1); q = np.einsum("i,tij,j->t", us[c], C, us[c])/us[c, 0]; W = np.linalg.cholesky(np.linalg.inv(cov[c][np.ix_(t, t)])).T; f, x2 = one(q[t], W, t, LT); o += [G.eff(C, us[c], LT, 4)[1]/s, f/s, x2]
        return np.array(o)
    o = ev(M); er = lambda j: np.sqrt((len(j)-1)*np.mean((j-j.mean(0))**2, 0)); e1, e2 = er(np.array([ev(x) for x in runj])), er(np.array([ev(x) for x in blkj])); e = np.maximum(e1, e2)
    return n, dict(L=L, runs=len(R), blocks=int(N), sq=[o[0], e[0]], m0=[o[1], e[1]], f0=[o[2], e[2], o[3]], m2=[o[4], e[4]], f2=[o[5], e[5], o[6]], ratio=float(np.nanmedian(e1[[0, 1, 4]]/e2[[0, 1, 4]])))
PTS.update(campaign())
if __name__ == "__main__":
    sel = sys.argv[1:]; PTS = {n: v for n, v in PTS.items() if not sel or n.split("|")[0] in sel}
    fn = "stage43/continuum_points.json"; out = json.load(open(fn)) if sel and os.path.exists(fn) else {}
    with ProcessPoolExecutor(5) as ex:
        for n, d in ex.map(point, PTS.items()): out[n] = d; print(f"{n:16s} L {d['L']} runs {d['runs']:3d} blocks {d['blocks']:4d} a√σ {d['sq'][0]:.4f}({d['sq'][1]:.4f})  0++ {d['m0'][0]:.2f}({d['m0'][1]:.2f}) fit {d['f0'][0]:.2f}({d['f0'][1]:.2f}) {d['f0'][2]:.1f}  2++ {d['m2'][0]:.2f}({d['m2'][1]:.2f}) fit {d['f2'][0]:.2f}({d['f2'][1]:.2f}) {d['f2'][2]:.1f}  run/block {d['ratio']:.2f}", flush=True)
    json.dump(out, open(fn, "w"), indent=1)
