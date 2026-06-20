#!/usr/bin/env python3
"""weak<->Higgs boundary via the GAUGE-FIELD screening discriminant (the U(1) V(R) port).

Reads gh_string Wfund/Wrep grids (W[R][T]) and extracts the static potential V(R) for the Higgs-rep (spin-3)
probe.  Physics (wilson_loop_rep doc; spin-3 = smallest screened rep):
  weak-coupling : spin-3 charge UNSCREENED -> V_rep(R) RISES (area law, sigma_rep>0)
  Higgs         : spin-3 charge SCREENED by the condensate -> V_rep(R) FLAT (perimeter, sigma_rep~0)
sigma_fund / Creutz is BLIND here (=0 in both deconfined phases). The fundamental (center-protected, never
screened) is reported as the boundary-#1 cross-check, not the weak<->Higgs locator.

V(R) from the T-decay: W(R,T) ~ A(R) exp(-V(R) T)  =>  V(R) = ln[ W(R,T) / W(R,T+1) ] (largest available T).
Screening flag: dV_rep = V_rep(Rmax) - V_rep(1).  >~ +0.1 -> RISING (weak);  ~0 / negative -> FLAT (Higgs).

  usage: su2_vr_screening.py <gh_string_out>   (or a kappa-scan dir; pass a glob)
"""
import sys, re, glob, numpy as np

def parse(fn):
    Wf, Wr = {}, {}
    beta = kap = None
    for ln in open(fn):
        if ln.startswith('# ') and 'L=' in ln and beta is None:
            mb = re.search(r'beta=([\d.]+)', ln); mk = re.search(r'kappa?=([\d.]+)', ln)
        p = ln.split()
        if len(p) >= 4 and p[0] in ('Wfund', 'Wrep'):
            R, T, v = int(p[1]), int(p[2]), float(p[3])
            (Wf if p[0] == 'Wfund' else Wr)[(R, T)] = v
    return Wf, Wr

def vofr(W):
    """V(R) = ln[W(R,T)/W(R,T+1)] at the largest T with both positive; returns {R: V}."""
    Rs = sorted({R for (R, T) in W})
    V = {}
    for R in Rs:
        Ts = sorted(T for (RR, T) in W if RR == R)
        best = None
        for T in Ts[:-1]:
            w1, w2 = W.get((R, T)), W.get((R, T+1))
            if w1 and w2 and w1 > 0 and w2 > 0:
                best = np.log(w1 / w2)            # later T overwrites -> largest-T estimate
        if best is not None: V[R] = best
    return V

def classify(fn):
    Wf, Wr = parse(fn)
    if not Wr: return None
    Vf, Vr = vofr(Wf), vofr(Wr)
    Rs = sorted(Vr)
    if len(Rs) < 2: return None
    dVr = Vr[Rs[-1]] - Vr[Rs[0]]                  # rep V(R) slope: +ve rising (weak), ~0 flat (Higgs)
    dVf = (Vf[max(Vf)] - Vf[min(Vf)]) if len(Vf) >= 2 else np.nan
    phase = 'Higgs(screened)' if dVr < 0.10 else 'weak(unscreened)'
    return dict(Vr=Vr, Vf=Vf, dVr=dVr, dVf=dVf, phase=phase, Rs=Rs)

files = []
for a in sys.argv[1:]:
    files += glob.glob(a)
if not files:
    print('usage: su2_vr_screening.py <gh_string_out | glob>'); sys.exit(0)

def meta(fn):
    m = re.search(r'_k([\d.]+)_b([\d.]+)_(hot|cold)', fn)
    return (float(m.group(2)), float(m.group(1)), m.group(3)) if m else (np.nan, np.nan, '?')

print(f'{"file":<34}{"beta":>5}{"kap":>5}{"st":>5} {"V_rep(R)":>22} {"dV_rep":>7}  weak<->Higgs')
for fn in sorted(files):
    c = classify(fn)
    if not c: continue
    b, k, st = meta(fn)
    vr = ' '.join(f'{c["Vr"][R]:.2f}' for R in c['Rs'])
    print(f'{fn.split("/")[-1]:<34}{b:>5.1f}{k:>5.1f}{st:>5} {vr:>22} {c["dVr"]:>7.3f}  {c["phase"]}')
print('\ndV_rep > 0.10 = spin-3 UNSCREENED (V rises) = WEAK-COUPLING; dV_rep ~ 0 = SCREENED (flat) = HIGGS.')
print('(Needs Rmax>=3 for a real slope: L6 Rmax=3, L8 Rmax=4; L4 Rmax=2 is a coarse 2-point check.)')
