#!/usr/bin/env python3
"""Regression tests for su2_llr_betaf.beta_f (the equal-WEIGHT first-order locator + back-bend gate):
  [1] monotone a1(A) (a pure crossover) -> returns None (the gate; the OLD code faked a finite beta_f).
  [2] symmetric back-bend -> beta_f == the symmetry level (absolute correctness).
  [3] asymmetric back-bend -> grid-converged, in range, AND differs from the old equal-HEIGHT answer
      (demonstrates the bug fix actually changes the number).
Run: python3 scripts/test_su2_llr_betaf.py   (exit 0 = all pass)."""
import os, sys, numpy as np, importlib.util as u
HERE = os.path.dirname(os.path.abspath(__file__))
spec = u.spec_from_file_location('bf', os.path.join(HERE, 'su2_llr_betaf.py'))
bf = u.module_from_spec(spec); spec.loader.exec_module(bf)

def ind_equal_weight(A, a1, ngrid=30000, nb=6000):
    """INDEPENDENT equal-weight reference: log-sum-exp basin weights on a fine grid + a beta-grid scan
    for the sign change (different code path from beta_f's bisection+trapz). Same physical quantity."""
    A = np.asarray(A, float); a1 = np.asarray(a1, float); o = np.argsort(A); A, a1 = A[o], a1[o]
    Ad = np.linspace(A[0], A[-1], ngrid); a1d = np.interp(Ad, A, a1)
    lr = np.concatenate([[0.0], np.cumsum(0.5*(a1d[1:]+a1d[:-1])*np.diff(Ad))])
    lse = lambda x: x.max() + np.log(np.sum(np.exp(x - x.max())))
    betas = np.linspace(a1d.min(), a1d.max(), nb); prev = None
    for b in betas:
        lnP = lr - b*Ad; i = 1 + int(np.argmin(lnP[1:-1]))
        d = lse(lnP[i:]) - lse(lnP[:i+1])               # log(W_hi / W_lo)
        if prev is not None and prev > 0 and d <= 0:
            return b
        prev = d
    return None

def old_equal_height(A, a1):
    """The OLD (buggy) global-argmax-flip == equal-peak-HEIGHT method, for contrast only."""
    A = np.asarray(A, float); a1 = np.asarray(a1, float); o = np.argsort(A); A, a1 = A[o], a1[o]
    lnrho = np.concatenate([[0.0], np.cumsum(0.5*(a1[1:]+a1[:-1])*np.diff(A))])
    betas = np.linspace(a1.min(), a1.max(), 4000); Amid = 0.5*(A[0]+A[-1])
    side = np.array([A[np.argmax(lnrho - b*A)] > Amid for b in betas])
    fl = np.where(side[:-1] & ~side[1:])[0]
    return 0.5*(betas[fl[0]]+betas[fl[0]+1]) if len(fl) else None

fails = 0

# [1] monotone a1 -> None
A = np.linspace(0.06, 0.48, 12); a1 = 3.0 - 2.0*(A-0.06)/(0.48-0.06)
r = bf.beta_f(A, a1)[0]
ok = r is None; fails += not ok
print(f"[1] monotone a1 -> {'None (OK)' if ok else f'FAIL: got {r}'}  "
      f"(old equal-height would have returned {old_equal_height(A, a1)})")

# [2] symmetric back-bend (van der Waals loop centred at Am) -> beta_f == b0
Am, rr, W, b0 = 0.27, 0.12, 1.0e3, 2.4
A = np.linspace(0.06, 0.48, 600)
a1 = b0 - 4*W*(A-Am)*((A-Am)**2 - rr**2)
r = bf.beta_f(A, a1)[0]
ok = r is not None and abs(r - b0) < 0.01; fails += not ok
print(f"[2] symmetric back-bend -> beta_f={r:.4f} (expect {b0}) {'OK' if ok else 'FAIL'}")

# [3] asymmetric back-bend: two basins of DIFFERENT WIDTH (real asymmetry -- a linear tilt would only
# relabel beta). Wider basin carries more weight, so equal-WEIGHT beta != equal-HEIGHT beta. Analytic a1.
A1, A2, k1, k2 = 0.18, 0.34, 4000.0, 1000.0     # basin 2 wider (k2<k1) -> more weight at beta=0
A = np.linspace(0.10, 0.42, 1200)               # keep tails finite (no 0/0 far from both peaks)
g1 = np.exp(-0.5*k1*(A-A1)**2); g2 = np.exp(-0.5*k2*(A-A2)**2); P = g1 + g2
lnrho = np.log(P)                               # beta0=0
a1 = -(k1*(A-A1)*g1 + k2*(A-A2)*g2) / P         # = d ln rho / dA, analytic
r = bf.beta_f(A, a1)[0]
ref = ind_equal_weight(A, a1)                    # independent equal-weight implementation
oh = old_equal_height(A, a1)                     # the old equal-HEIGHT answer
matches = r is not None and ref is not None and abs(r - ref) < 0.01*abs(r)   # agree to 1% (relative)
inrange = r is not None and a1.min() < r < a1.max()
differs = oh is not None and r is not None and abs(r - oh) > 0.1            # EW != EH for asymmetric lobes
ok = matches and inrange and differs; fails += not ok
print(f"[3] asymmetric (unequal widths) -> beta_f={r:.4f}, independent solver={ref:.4f} "
      f"({'match OK' if matches else 'FAIL'}); old equal-height={oh:.4f}, |EW-EH|={abs(r-oh):.4f} "
      f"{'(differs, OK)' if differs else '(FAIL: same)'}")

print("\nALL PASS" if fails == 0 else f"\n{fails} TEST(S) FAILED")
sys.exit(1 if fails else 0)
