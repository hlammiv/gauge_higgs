#!/usr/bin/env python3
"""EQUAL-WEIGHT (Borgs-Kotecky) first-order kappa_f from a 1D-B LLR a2(b) microcanonical curve.

Input: a su2_llr GH_LLR_BAXIS output (columns: b0 B0 a2 acc_matter resid_b meanB avg_plaq L_link side).
a2(B) is built as an EFFECTIVE kappa (driver convention): the RM pins <B>=B0 in the windowed ensemble
exp(+2 a2 B) rho(B), so at the fixed point  a2(B) = -(1/2) d ln rho / dB  and the canonical weight is
  ln P_kappa(B) = ln rho(B) + 2 kappa B,   ln rho(B) = -2 * integral(a2 dB).
At a 1st-order matter-freezing transition ln P_kappa is DOUBLE-peaked; kappa_f = the kappa where the two
basins carry EQUAL integrated PROBABILITY, split at the ln P barrier minimum. (Maxwell equal-AREA on a2(b)
gives the same kappa_f to leading order; this is the asymmetric-lobe-correct refinement.)

Two guards (same as su2_llr_betaf.py, sign-flipped for the kappa axis):
  * BACK-BEND GATE: a2(B) must be non-monotone (a van der Waals loop; some level crossed >=3 times).
    Monotone a2(B) => NO transition (Elitzur matter CROSSOVER) -> return None, do not fake a number.
  * EQUAL-WEIGHT (not height): integrate the two basin probabilities, bisect kappa to equalise them.
Latent heat = the B-gap (in b=L_link units) between the two coexisting peaks (-> 0 at the triple point).

  usage: su2_llr_kappaf.py <llr_baxis_out> [--plot out.png]
"""
import sys, re, numpy as np

def load(fn, resid_max=0.04):
    """columns: b0 B0 a2 acc_matter resid_b meanB ... . Keep well-sampled cells (resid_b<=resid_max);
    on duplicate b keep the smaller-resid one. Returns b, B, a2, meanB."""
    best = {}                                        # b0 -> (resid, B, a2, meanB)
    for ln in open(fn):
        if ln.startswith('#') or not ln.strip(): continue
        p = ln.split()
        if len(p) < 3: continue
        try: bb, BB, aa = float(p[0]), float(p[1]), float(p[2])
        except ValueError: continue
        resid = float(p[4]) if len(p) > 4 else 0.0
        mB = float(p[5]) if len(p) > 5 else float('nan')
        if resid > resid_max: continue
        key = round(bb, 5)
        if key not in best or resid < best[key][0]: best[key] = (resid, BB, aa, mB)
    b = np.array(sorted(best))
    B  = np.array([best[k][1] for k in b]); a2 = np.array([best[k][2] for k in b])
    mB = np.array([best[k][3] for k in b])
    return b, B, a2, mB

def kappa_f(B, a2, ngrid=4000):
    """EQUAL-WEIGHT first-order kappa_f from a back-bending a2(B)=-(1/2) d ln rho/dB. Returns
    (kf, lnrho_cells, B1, B2) with B1<B2 the coexisting peaks, or (None, lnrho_cells, None, None) if
    a2(B) is MONOTONE (Elitzur crossover) or no equal-weight kappa exists."""
    B = np.asarray(B, float); a2 = np.asarray(a2, float)
    o = np.argsort(B); B = B[o]; a2 = a2[o]
    Bd = np.linspace(B[0], B[-1], ngrid)
    a2d = np.interp(Bd, B, a2)
    G = np.concatenate([[0.0], np.cumsum(0.5*(a2d[1:]+a2d[:-1])*np.diff(Bd))])  # integral a2 dB
    lnrho_d = -2.0 * G                                                          # ln rho(B) = -2 integral a2 dB
    lnrho_cells = np.interp(B, Bd, lnrho_d)
    # BACK-BEND GATE: need a level crossed >=3 times by a2(B) (S-shape / van der Waals loop).
    def ncross(c):
        s = np.sign(a2d - c); s = s[s != 0]
        return int(np.sum(s[1:] != s[:-1])) if s.size else 0
    lo, hi = float(a2d.min()), float(a2d.max())
    if not (hi - lo > 1e-9 and any(ncross(c) >= 3 for c in np.linspace(lo, hi, 200)[1:-1])):
        return None, lnrho_cells, None, None             # monotone -> Elitzur crossover, NOT first-order
    # EQUAL-WEIGHT: ln P = ln rho + 2 kappa B, split at the interior barrier (ln P minimum), equalise
    # basin probabilities. imbalance=ln(W_hi/W_lo) is monotone INCREASING in kappa (higher kappa favours high-B).
    def imbalance(k):
        lnP = lnrho_d + 2.0*k*Bd
        i = 1 + int(np.argmin(lnP[1:-1]))
        m = float(lnP.max())
        wlo = np.trapz(np.exp(lnP[:i+1] - m), Bd[:i+1])
        whi = np.trapz(np.exp(lnP[i:]   - m), Bd[i:])
        return np.log(whi) - np.log(wlo)
    klo, khi = lo, hi                                     # a2 is in kappa units -> bracket by its own range
    if imbalance(klo) * imbalance(khi) > 0:
        return None, lnrho_cells, None, None              # no equal-weight kappa in [min a2, max a2]
    for _ in range(80):                                   # bisection (imbalance<0 => kappa too low)
        km = 0.5*(klo+khi)
        if imbalance(km) < 0: klo = km
        else: khi = km
    kf = 0.5*(klo+khi)
    lnP = lnrho_d + 2.0*kf*Bd
    i = 1 + int(np.argmin(lnP[1:-1]))
    B1 = float(Bd[:i+1][np.argmax(lnP[:i+1])])
    B2 = float(Bd[i:][np.argmax(lnP[i:])])
    return kf, lnrho_cells, B1, B2

def main():
    if len(sys.argv) < 2: print(__doc__); return
    fn = sys.argv[1]
    b, B, a2, mB = load(fn)
    if len(B) < 4: print(f"only {len(B)} usable cells; need >=4"); return
    txt = open(fn).read()
    mb = re.search(r'beta=([\d.]+)', txt); bet = float(mb.group(1)) if mb else float('nan')
    mn = re.search(r'n_tile=([\d.]+)', txt); nbond = float(mn.group(1)) if mn else 1.0
    kf, lnrho, B1, B2 = kappa_f(B, a2)
    if kf is None:
        print(f"beta={bet}: NO equal-weight crossover found (a2(b) monotonic -> Elitzur matter CROSSOVER, "
              f"not 1st-order). a2 range [{a2.min():.3f},{a2.max():.3f}]  (b in [{b.min():.3f},{b.max():.3f}])")
        return
    lat = (B2-B1)/nbond if (B1 is not None and B2 is not None) else float('nan')
    print(f"beta={bet:.4f}:  kappa_f = {kf:.4f}   (latent heat Delta b = {lat:.4f}; "
          f"coexist b1={B1/nbond:.3f}, b2={B2/nbond:.3f})")
    if '--plot' in sys.argv:
        out = sys.argv[sys.argv.index('--plot')+1]
        import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
        ax[0].plot(B/nbond, a2, '-o', ms=4); ax[0].axhline(kf, ls='--', color='r', label=f'kappa_f={kf:.3f}')
        ax[0].set_xlabel('b = B/n_bond = L_link'); ax[0].set_ylabel('a2 = effective kappa')
        ax[0].set_title(f'LLR a2(b), beta={bet:.2f} (Maxwell level = kappa_f)'); ax[0].legend(); ax[0].grid(alpha=.3)
        lnP = lnrho + 2.0*kf*B
        ax[1].plot(B/nbond, lnP-lnP.max(), '-o', ms=4); ax[1].set_xlabel('b'); ax[1].set_ylabel('ln P_kappaf(B) (shifted)')
        ax[1].set_title('canonical ln P at kappa_f (equal-WEIGHT double peak)'); ax[1].grid(alpha=.3)
        if B1: ax[1].axvline(B1/nbond, ls=':', color='g')
        if B2: ax[1].axvline(B2/nbond, ls=':', color='purple')
        plt.tight_layout(); plt.savefig(out, dpi=120); print(f"wrote {out}")

if __name__ == '__main__': main()
