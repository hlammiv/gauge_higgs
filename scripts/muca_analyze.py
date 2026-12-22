#!/usr/bin/env python3
"""Equal-weight beta_c from u1_muca output.  muca_analyze.py <dir>
Condition fixed before any run: W_ordered = D W_Errors: scatter over seeds.
SU(2)->2T (su2_muca): D = |Hom(Z^4,2T)|/|2T| = 244 (commuting quadruples / 24; computed, not fitted)., the number of ground states of the
deconfined Z_q phase on T^4 (flat connections q^4 / global gauge q); D=1 is also printed. Both must meet as L grows.
Phases are split at the minimum of P(A) between its two highest peaks. Errors: scatter over seeds."""
import glob, sys, numpy as np
from collections import defaultdict
def solve(e, lr, Np, D, lo=.3, hi=1.3):
    A = e*Np
    def f(b):
        lp = lr - b*A; lp = lp - lp.max(); sm = np.convolve(np.pad(lp, 3, mode='edge'), np.ones(7)/7, 'valid')
        pk = [i for i in range(3, len(sm)-3) if sm[i] == sm[i-3:i+4].max()]
        if len(pk) < 2: return None
        i = max(pk, key=lambda j: sm[j]); o = [j for j in pk if abs(j-i) > len(e)//12]
        if not o: return None
        j = max(o, key=lambda j: sm[j]); a, c = sorted((i, j)); m = a + int(np.argmin(sm[a:c+1])); P = np.exp(lp)
        return np.log(P[:m].sum()) - np.log(P[m:].sum()) - np.log(D), min(sm[a], sm[c]) - sm[m]
    # coarse scan for the sign change, then the original fine grid only around it (whole fine grid if the coarse scan finds none)
    g = np.linspace(lo, hi, 2001); v = [(b, r) for b in g[::40] if (r := f(b))]; w = [b0 for (b0, r0), (b1, r1) in zip(v, v[1:]) if r0[0] < 0 <= r1[0]]
    v = [(b, r) for b in (g[(g >= w[0]-1e-12) & (g <= w[0]+40*(g[1]-g[0])+1e-12)] if w else g) if (r := f(b))]
    for (b0, r0), (b1, r1) in zip(v, v[1:]):
        if r0[0] < 0 <= r1[0]:
            for _ in range(40):
                bm = (b0+b1)/2; r = f(bm)
                if r is None: return None
                if r[0] < 0: b0 = bm
                else: b1 = bm
            return b0, f(b0)[1]
R = defaultdict(list)
for fn in sorted(glob.glob(sys.argv[1] + "/*.out")):
    t = open(fn).read().split('\n')
    su2 = t[0].startswith('# su2_muca')
    if not (su2 or t[0].startswith('# u1_muca')): continue
    h = dict(x.split('=') for x in t[0].split()[2:]); trips = int(t[1].split()[-1]); q, L = h['q'] if su2 else int(h['q']), int(h['L']); D = {'2T': 244, '2O': 392, '2I': 636}[q] if su2 else q**3; rng = ({'2T': (1.5, 3.5), '2O': (2, 5), '2I': (4, 8)}[q] if su2 else (.3, 1.3))   # D: scripts/hom_count.py
    d = np.array([list(map(float, l.split())) for l in t[2:] if l]); d = d[d[:, 2] > 0]; Np = 6*L**4
    x, y = solve(d[:, 0], d[:, 1], Np, D, *rng), solve(d[:, 0], d[:, 1], Np, 1, *rng)
    if x is None or y is None: print(fn, "NO two-phase solution, trips", trips); continue
    R[q, float(h['kappa']), L].append((x[0], y[0], x[1], trips))
print(" q kappa L seeds  beta_c(D=q^3)  err     beta_c(D=1)   barrier  trips(min)")
for k, v in sorted(R.items()):
    v = np.array(v); n = len(v); s = v.std(0, ddof=1)/n**.5 if n > 1 else [np.nan]*4
    print(f"{k[0]:>2} {k[1]:5g} {k[2]} {n:4d}   {v[:,0].mean():.5f}    {s[0]:.5f}   {v[:,1].mean():.5f}     {v[:,2].mean():.1f}     {int(v[:,3].min())}")
