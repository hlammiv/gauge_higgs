#!/usr/bin/env python3
"""Forward-model fit of the unitary-gauge link half-trace histogram to recover the 2T multiplicities
and kill the Q12 twin. Model: rho(x) = sum_i A_i N(x; x_i, sigma_i) + c0, positions x_i fixed at the
five 2T values {-1,-1/2,0,+1/2,+1}, widths tied by sigma_i = |sin theta_i|*sig_theta + sig_floor
(coset broadening delta_x ~ sin(theta) delta_theta; edges +-1 are intrinsically narrow), amplitudes
A_i>=0 free, flat continuum c0. Discriminator n(0)/n(+-1/2): 2T=6/8=0.75, Q12=6/2=3.0.

Also fits the two CONSTRAINED models (amplitudes locked to 2T {1,8,6,8,1} and Q12 {1,2,6,2,1}) and
compares reduced-chi^2 -> which group the shape actually is.

  usage: su2_bt_linkhist_fit.py <file_or_dir> ...
"""
import sys, glob, os, re
import numpy as np
from scipy.optimize import least_squares

X2T = np.array([-1.0, -0.5, 0.0, 0.5, 1.0])
THETA = np.arccos(np.clip(X2T, -1, 1))          # 180,120,90,60,0 deg
SINT = np.abs(np.sin(THETA))                     # 0, .866, 1, .866, 0
W_2T = np.array([1, 8, 6, 8, 1], float)
W_Q12 = np.array([1, 2, 6, 2, 1], float)

def load(fn):
    x, d = [], []
    kap = beta = np.nan
    for ln in open(fn):
        if ln.startswith('#'):
            m = re.search(r'kappa=([\d.]+) beta=([\d.]+)', ln)
            if m: kap, beta = float(m.group(1)), float(m.group(2))
            continue
        p = ln.split()
        if len(p) >= 3: x.append(float(p[0])); d.append(float(p[2]))
    return kap, beta, np.array(x), np.array(d)

def gauss(x, mu, sig):
    sig = max(sig, 1e-3)
    return np.exp(-0.5 * ((x - mu) / sig) ** 2) / (sig * np.sqrt(2 * np.pi))

def model(x, A, sig_theta, sig_floor, c0):
    sig = SINT * sig_theta + sig_floor
    return sum(A[i] * gauss(x, X2T[i], sig[i]) for i in range(5)) + c0

def fit_free(x, d):
    # params: A0..A4, sig_theta, sig_floor, c0
    def resid(p):
        return model(x, p[:5], p[5], p[6], p[7]) - d
    p0 = [0.1, 0.3, 0.25, 0.3, 0.1, 0.15, 0.05, 0.1]
    lo = [0]*5 + [0.02, 0.005, 0.0]
    hi = [10]*5 + [0.6, 0.3, 2.0]
    r = least_squares(resid, p0, bounds=(lo, hi), max_nfev=20000)
    A = r.x[:5]
    chi2 = np.sum(r.fun**2) / max(1, len(x) - 8)
    return A, r.x[5], r.x[6], r.x[7], chi2

def fit_constrained(x, d, W):
    # amplitudes locked to W ratios: params = overall scale, sig_theta, sig_floor, c0
    def resid(p):
        A = p[0] * W
        return model(x, A, p[1], p[2], p[3]) - d
    p0 = [0.02, 0.15, 0.05, 0.1]
    r = least_squares(resid, p0, bounds=([0, 0.02, 0.005, 0], [5, 0.6, 0.3, 2.0]), max_nfev=20000)
    return np.sum(r.fun**2) / max(1, len(x) - 4)

files = []
for a in sys.argv[1:]:
    files += glob.glob(os.path.join(a, 'link_*.dat')) if os.path.isdir(a) else [a]
files = sorted(files, key=lambda f: (float(re.search(r'_k([\d.]+)_', f).group(1)),
                                     float(re.search(r'_b([\d.]+?)[._]', f).group(1))))
print(f"{'kappa':>5} {'beta':>5} | {'A(-1)':>6} {'A(-1/2)':>7} {'A(0)':>6} {'A(1/2)':>6} {'A(1)':>6} | "
      f"{'n0/nhalf':>8} | {'chi2_free':>9} {'chi2_2T':>8} {'chi2_Q12':>8} | fit says")
print(f"{'2T tgt':>11} |                                            |    {6/8:>5.2f}   |")
print(f"{'Q12 tgt':>11} |                                            |    {6/2:>5.2f}   |")
print("-"*112)
for fn in files:
    kap, beta, x, d = load(fn)
    if len(x) < 30: continue
    A, sth, sfl, c0, chi2f = fit_free(x, d)
    c2_2T = fit_constrained(x, d, W_2T)
    c2_Q12 = fit_constrained(x, d, W_Q12)
    nhalf = 0.5 * (A[1] + A[3])
    r0 = A[2] / nhalf if nhalf > 1e-6 else np.nan
    says = '2T' if c2_2T < c2_Q12 * 0.8 else ('Q12' if c2_Q12 < c2_2T * 0.8 else 'ambiguous')
    print(f"{kap:>5.1f} {beta:>5.2f} | {A[0]:>6.3f} {A[1]:>7.3f} {A[2]:>6.3f} {A[3]:>6.3f} {A[4]:>6.3f} | "
          f"{r0:>8.2f} | {chi2f:>9.2e} {c2_2T:>8.1e} {c2_Q12:>8.1e} | {says}")
