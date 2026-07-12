#!/usr/bin/env python3
"""Integrated autocorrelation time tau_int of plaq + L_link from the GH_DUMP_LLINK time series,
per point, cold vs hot -> the equilibration gate + the stats the grid needs.
  usage: su2_bt_tauint.py [dir]"""
import sys, glob, re, os, numpy as np
def tau_int(x, c=6.0):
    x = np.asarray(x, float); x = x - x.mean(); n = len(x)
    if n < 50 or x.std() == 0: return np.nan
    v = np.correlate(x, x, 'full')[n-1:] / (np.arange(n,0,-1)*x.var())
    t = 0.5
    for w in range(1, n):
        t += v[w]
        if w >= c*t: break
    return t
d = sys.argv[1] if len(sys.argv)>1 else 'su2_bt_B/phase1_calib'
pts={}
for f in glob.glob(os.path.join(d,'ser_k*_b*_*.dat')):
    m=re.search(r'ser_k([\d.]+)_b([\d.]+)_(cold|hot)',os.path.basename(f))
    if not m: continue
    k,b,st=float(m.group(1)),float(m.group(2)),m.group(3)
    L,P=[],[]
    for ln in open(f):
        if ln.startswith('#'): continue
        p=ln.split()
        if len(p)>=2:
            try: L.append(float(p[0])); P.append(float(p[1]))
            except: pass
    # drop first 20% as extra burn-in for the tau estimate
    n0=len(P)//5
    pts[(k,b,st)]=(tau_int(P[n0:]), tau_int(L[n0:]), np.mean(P[n0:]), np.mean(P[:n0//2]) if n0>4 else np.nan)
print(f"{'kappa':>5} {'beta':>5} {'start':>5} | {'tau(plaq)':>9} {'tau(Llink)':>10} | {'plaq_end':>8} {'plaq_early':>10}  drift?")
tmax=0
for (k,b,st) in sorted(pts):
    tp,tl,pe,pearly=pts[(k,b,st)]
    drift='' if (np.isnan(pearly) or abs(pe-pearly)<3*0.01) else 'DRIFT!'
    if tp==tp: tmax=max(tmax,tp)
    if tl==tl: tmax=max(tmax,tl)
    print(f"{k:>5g} {b:>5.2f} {st:>5} | {tp:>9.1f} {tl:>10.1f} | {pe:>8.4f} {pearly:>10.4f}  {drift}")
print(f"\n  tau_max = {tmax:.0f}  ->  recommend ntherm >= {int(20*tmax)}, nmeas >= {int(150*tmax)} (150 indep samples)")

# ---- equilibration GATE: pair hot vs cold per (k,b); flag metastable + under-sampled ----
NMEAS = 2500
kbs = sorted({(k, b) for (k, b, st) in pts})
print(f"\n{'kappa':>5} {'beta':>5} | {'plaq_cold':>9} {'plaq_hot':>8} {'|diff|':>7} | {'tau_max':>7} {'nindep':>6}  verdict")
n_ok = n_meta = n_under = n_partial = 0
for (k, b) in kbs:
    c = pts.get((k, b, 'cold')); h = pts.get((k, b, 'hot'))
    if not (c and h):
        n_partial += 1; continue
    pc, ph = c[2], h[2]
    diff = abs(pc - ph)
    tau = max([t for t in (c[0], c[1], h[0], h[1]) if t == t] or [np.nan])
    nindep = NMEAS / tau if tau == tau and tau > 0 else np.nan
    meta = diff > 0.02                      # branches disagree -> metastable / freezing bistability
    under = nindep == nindep and nindep < 150
    v = 'META(1st-order?)' if meta else ('UNDER-SAMPLED' if under else 'ok')
    n_meta += meta; n_under += (under and not meta); n_ok += (not meta and not under)
    print(f"{k:>5g} {b:>5.2f} | {pc:>9.4f} {ph:>8.4f} {diff:>7.4f} | {tau:>7.1f} {nindep:>6.0f}  {v}")
print(f"\n  GATE: {n_ok} ok, {n_meta} metastable (hot!=cold -> freezing line, expected & physical), "
      f"{n_under} under-sampled (nindep<150 -> extend), {n_partial} single-branch (waiting on pair)")
print("  metastable = PHYSICS (1st-order freezing bistability), keep both branches; under-sampled = action item")
