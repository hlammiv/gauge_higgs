#!/usr/bin/env python3
"""Where is the T = 8 peak of S1080p? Curves <|P|>(T/Tc) and chi(T/Tc) measured at T = 6 (18^3x6, same L/T) fitted to the 24^3x8 points; two parameters: s_c and one normalisation z of P. T/Tc from b(s) (12^4 map) and the Necco-Sommer a(b).
Errors: bootstrap over the independent runs of both lattices. PP_REF = group of the T = 6 curve."""
import sys, os, glob, re, numpy as np
sys.argv = ["x", "stage41"]; sys.path.insert(0, "scripts"); import poly_fss as p
SK = float(os.environ.get("PP_SKIP", .1)); rng = np.random.default_rng(3); la = lambda b: -1.6804-1.7331*(b-6)+.7849*(b-6)**2-.4428*(b-6)**3
def load(g, lat):
    X = {}
    for f in sorted(glob.glob(f"stage41/D_{g}_{lat}_*.out")):
        if lat != "18x6" and not os.path.exists(f[:-3]+"done"): continue   # the T = 6 runs of S1080p were cut at 2713-2975 of 3000
        m = re.search(r"x\d_([\d.]+)_([rc]\d+)", f); r = np.array([l.split()[1:4] for l in open(f) if l.startswith("PL") and len(l.split()) >= 4 and l.endswith("\n")], float)
        X.setdefault(float(m[1]), {}).setdefault(m[2], []).append(r)
    return {s: [np.concatenate(q) for q in v.values()] for s, v in X.items()}
def curve(X, V, th):                                  # multi-histogram: <|P|>, chi on a fine grid
    S = np.array(sorted(X)); R = [np.concatenate([r[int(SK*len(r))::th] for r in X[s]]) for s in S]; p.F0 = (); e, d, s0 = p.wham([r[:, 2] for r in R], S, np.array([len(r) for r in R], float))
    P = np.concatenate([np.hypot(r[:, 0], r[:, 1]) for r in R]); G = np.linspace(S[0], S[-1], 81); o = []
    for s in G: w = (s-s0)*e-d; w = np.exp(w-w.max()); w /= w.sum(); a = w@P; o.append((a, V*(w@P**2-a*a)))
    return G, np.array(o)
ref = os.environ.get("PP_REF", "S1080p"); TG = os.environ.get("PP_TARGET", "S1080p"); M6, M8 = p.bmap(ref), p.bmap(TG); A6, A8 = load(ref, "18x6"), load(TG, "24x8"); lb = lambda M, s: la(np.interp(s, M[:, 0], M[:, 1])); S8 = np.array(sorted(A8)); nb = int(os.environ.get("PP_N", 40)); grid = np.arange(.925, .990, .0005)
s_ = np.array([[(np.hypot(r[:, 0], r[:, 1])[int(SK*len(r)):].mean()) for r in A8[s]] for s in S8]); print("runs", ref, {s: len(v) for s, v in A6.items()}, "T=8 <|P|> per run\n", np.round(s_, 4))
bs = lambda X: {s: [v[i] for i in rng.integers(0, len(v), len(v))] for s, v in X.items()}
# error model of the T = 8 points: run-to-run scatter, relative, pooled over the strengths
rel = np.sqrt(np.mean(s_.var(1, ddof=1)/s_.mean(1)**2)/s_.shape[1]); print("relative error of <|P|> per strength %.2f" % rel)
def fit(X6, X8, pr=False):
    G, C = curve(X6, 18**3, 6); sc6 = G[C[:, 1].argmax()]; t6 = lb(M6, sc6)-lb(M6, G); y = np.array([np.mean([np.hypot(r[:, 0], r[:, 1])[int(SK*len(r)):].mean() for r in X8[s]]) for s in S8]); best = []
    for sc in grid:                                   # ln(T/Tc) of the points for this s_c
        t = lb(M8, sc)-lb(M8, S8); m = np.interp(t, t6, C[:, 0]); m0 = m
        l = np.log(y/m); z = l.mean(); best.append((((l-z)**2).sum()/rel**2, np.exp(z)))
    b = np.array(best); i = b[:, 0].argmin()
    if pr:
        print("T=6 peak s_c %.4f; ln(T/Tc) covered at T=6: %.3f ... %.3f" % (sc6, t6[0], t6[-1])); ok = grid[b[:, 0] < b[i, 0]+1]; ok2 = grid[b[:, 0] < b[i, 0]+4]; print("best s_c %.4f z %.2f chi2 %.1f/3; chi2+1: %.4f-%.4f; chi2+4: %.4f-%.4f" % (grid[i], b[i, 1], b[i, 0], ok[0], ok[-1], ok2[0], ok2[-1]))
        for s in (.935, .94, .945, .95, .955, .96, .965, .97): j = abs(grid-s).argmin(); print("  s_c %.3f chi2 %.1f z %.2f b %.3f" % (s, *b[j], np.interp(s, M8[:, 0], M8[:, 1])))
    return grid[i]
fit(A6, A8, True); q = [fit(bs(A6), bs(A8)) for _ in range(nb)]; print("bootstrap s_c: percentiles 2.5 16 50 84 97.5:", np.round(np.percentile(q, (2.5, 16, 50, 84, 97.5)), 4))
