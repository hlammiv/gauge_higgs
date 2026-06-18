#!/usr/bin/env python3
"""EQUAL-WEIGHT (Borgs-Kotecky) first-order beta_f from an LLR a1(e) microcanonical curve.

Input: a su2_llr output file (columns: e0 A0 a1 acc_hmc resid_e meanE avg_plaq L_link side).
a1(A0) = d ln rho / dA  (the microcanonical beta as a function of the extensive gauge energy A).
Canonical weight ln P_beta(A) = ln rho(A) - beta*A,  ln rho(A) = cumulative integral of a1 dA. At a
1st-order transition ln P_beta is DOUBLE-peaked; beta_f = the beta where the two basins carry EQUAL
integrated PROBABILITY (free-energy-degenerate phases), split at the ln P barrier minimum.

Two guards make this honest (the old version had neither -- it located the global-argmax-flip, which is
equal-peak-HEIGHT not equal-WEIGHT, and emitted a spurious finite beta_f even on a pure crossover):
  * BACK-BEND GATE: a1(A) must be non-monotone (a van der Waals loop -- some beta level crossed >=3
    times). If a1 is monotone there is NO transition; we return None instead of faking one.
  * EQUAL-WEIGHT (not height): we integrate the two basin probabilities and bisect beta to equalise
    them. Equal-height == equal-weight only for symmetric lobes; real lobes are asymmetric.
Latent heat = the A-gap between the two coexisting peaks (-> 0 at kappa*).

  usage: su2_llr_betaf.py <llr_out_file> [--plot out.png]
"""
import sys, re, numpy as np

def load(fn, resid_max=0.04):
    """columns: e0 A0 a1 acc_hmc resid_e meanE avg_plaq L_link [side]. Keep only well-sampled cells
    (resid_e <= resid_max); on duplicate e (two-sided overlap) keep the smaller-resid one. Returns
    e, A, a1, meanE -- meanE is the action density the cell ACTUALLY equilibrated to (which physical
    branch it sits on), needed to detect a branch-pinned (single-branch) construction."""
    best = {}                                    # e0 -> (resid, A, a1, meanE)
    for ln in open(fn):
        if ln.startswith('#') or not ln.strip(): continue
        p = ln.split()
        if len(p) < 3: continue
        try: ee, AA, aa = float(p[0]), float(p[1]), float(p[2])
        except ValueError: continue
        if 'DRIVE_FAIL' in ln: continue
        resid = float(p[4]) if len(p) > 4 else 0.0
        mE = float(p[5]) if len(p) > 5 else float('nan')
        if resid > resid_max: continue           # poorly-sampled cell (failed to confine)
        key = round(ee, 5)
        if key not in best or resid < best[key][0]: best[key] = (resid, AA, aa, mE)
    e = np.array(sorted(best))
    A = np.array([best[k][1] for k in e]); a1 = np.array([best[k][2] for k in e])
    mE = np.array([best[k][3] for k in e])
    return e, A, a1, mE

def beta_f(A, a1, ngrid=4000):
    """EQUAL-WEIGHT first-order beta_f from a back-bending a1(A)=d ln rho/dA. Returns
    (bf, lnrho_cells, A1, A2) with A1<A2 the coexisting peaks, or (None, lnrho_cells, None, None) if
    a1(A) is MONOTONE (crossover -- no transition; we refuse to emit a number) or no equal-weight beta
    exists. a1 is linearly interpolated onto a dense A-grid before integrating, so the basin weights are
    not dominated by the few measured cells. Equal-WEIGHT (basin probability), NOT equal-peak-height."""
    A = np.asarray(A, float); a1 = np.asarray(a1, float)
    o = np.argsort(A); A = A[o]; a1 = a1[o]
    Ad = np.linspace(A[0], A[-1], ngrid)
    a1d = np.interp(Ad, A, a1)
    lnrho_d = np.concatenate([[0.0], np.cumsum(0.5*(a1d[1:]+a1d[:-1])*np.diff(Ad))])
    lnrho_cells = np.interp(A, Ad, lnrho_d)
    # BACK-BEND GATE: need a beta level crossed >=3 times by a1(A) (S-shape / van der Waals loop).
    def ncross(b):
        s = np.sign(a1d - b); s = s[s != 0]
        return int(np.sum(s[1:] != s[:-1])) if s.size else 0
    lo, hi = float(a1d.min()), float(a1d.max())
    if not (hi - lo > 1e-9 and any(ncross(b) >= 3 for b in np.linspace(lo, hi, 200)[1:-1])):
        return None, lnrho_cells, None, None        # monotone -> crossover, NOT first-order
    # EQUAL-WEIGHT: ln P=ln rho-beta A, split at the interior barrier (ln P minimum), equalise basin
    # probabilities. imbalance=ln(W_hi/W_lo) is monotone DECREASING in beta (higher beta favours low-A).
    def imbalance(b):
        lnP = lnrho_d - b*Ad
        i = 1 + int(np.argmin(lnP[1:-1]))            # barrier = interior ln P minimum
        m = float(lnP.max())
        wlo = np.trapz(np.exp(lnP[:i+1] - m), Ad[:i+1])
        whi = np.trapz(np.exp(lnP[i:]   - m), Ad[i:])
        return np.log(whi) - np.log(wlo)
    blo, bhi = lo, hi
    if imbalance(blo) * imbalance(bhi) > 0:
        return None, lnrho_cells, None, None         # no equal-weight beta in [min a1, max a1]
    for _ in range(80):                               # bisection (imbalance>0 => beta too low)
        bm = 0.5*(blo+bhi)
        if imbalance(bm) > 0: blo = bm
        else: bhi = bm
    bf = 0.5*(blo+bhi)
    lnP = lnrho_d - bf*Ad
    i = 1 + int(np.argmin(lnP[1:-1]))
    A1 = float(Ad[:i+1][np.argmax(lnP[:i+1])])
    A2 = float(Ad[i:][np.argmax(lnP[i:])])
    return bf, lnrho_cells, A1, A2

def main():
    if len(sys.argv) < 2: print(__doc__); return
    fn = sys.argv[1]
    e, A, a1, mE = load(fn)
    if len(A) < 4: print(f"only {len(A)} usable cells; need >=4"); return
    if not (np.any(mE < 0.25) and np.any(mE > 0.35)):
        print(f"WARNING: surviving cells span meanE [{np.nanmin(mE):.3f},{np.nanmax(mE):.3f}] -- "
              f"single-branch (no coexistence gap sampled); beta_f BRANCH-PINNED, not a real Maxwell crossing")
    # recover kappa + n_plaq from the header for reporting
    txt = open(fn).read()
    mk = re.search(r'kappa=([\d.]+)', txt); kap = float(mk.group(1)) if mk else float('nan')
    mn = re.search(r'n_plaq=([\d.]+)', txt); nplaq = float(mn.group(1)) if mn else 1.0
    bf, lnrho, A1, A2 = beta_f(A, a1)
    if bf is None:
        print(f"kappa={kap}: NO equal-weight crossover found (a1(e) monotonic -> crossover, not 1st-order). "
              f"a1 range [{a1.min():.3f},{a1.max():.3f}]")
        return
    lat = (A2-A1)/nplaq if (A1 is not None and A2 is not None) else float('nan')
    print(f"kappa={kap:.3f}:  beta_f = {bf:.4f}   (latent heat Delta e = {lat:.4f}; "
          f"coexist e1={A1/nplaq:.3f}, e2={A2/nplaq:.3f})")
    if '--plot' in sys.argv:
        out = sys.argv[sys.argv.index('--plot')+1]
        import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
        ax[0].plot(A/nplaq, a1, '-o', ms=4); ax[0].axhline(bf, ls='--', color='r', label=f'beta_f={bf:.3f}')
        ax[0].set_xlabel('e = A/n_plaq = 1-avg_plaq'); ax[0].set_ylabel('a1 = d ln rho/dA (microcanonical beta)')
        ax[0].set_title(f'LLR a1(e), kappa={kap:.2f} (Maxwell level = beta_f)'); ax[0].legend(); ax[0].grid(alpha=.3)
        lnP = lnrho - bf*A
        ax[1].plot(A/nplaq, lnP-lnP.max(), '-o', ms=4); ax[1].set_xlabel('e'); ax[1].set_ylabel('ln P_betaf(A) (shifted)')
        ax[1].set_title('canonical ln P at beta_f (equal-WEIGHT double peak)'); ax[1].grid(alpha=.3)
        if A1: ax[1].axvline(A1/nplaq, ls=':', color='g');
        if A2: ax[1].axvline(A2/nplaq, ls=':', color='purple')
        plt.tight_layout(); plt.savefig(out, dpi=120); print(f"wrote {out}")

if __name__ == '__main__': main()
