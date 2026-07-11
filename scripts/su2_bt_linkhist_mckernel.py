#!/usr/bin/env python3
"""PRECISION weights via the PHYSICAL (non-Gaussian) kernel. The unitary-gauge reduced link is
U = h exp(i xi.sigma/2), h in 2T, xi = isotropic-Gaussian coset fluctuation (2T acts irreducibly on
su(2) => the invariant quadratic form is proportional to delta_ab => one width sigma). Exact:
   x = cos(th)cos(|xi|/2) - sin(th) sin(|xi|/2) (xi_z/|xi|)     [n_h = z by isotropy]
The per-2T-value kernel K_i(x;sigma) is MC'd from ONE fixed base of unit-Gaussian xi (scaled by sigma,
so K is a smooth function of sigma for least_squares). Model rho(x)=sum_i n_i K_i(x;sigma)+c0; n_i free
=> read the weights. Also fit 2T-locked {1,8,6,8,1} and Q12-locked {1,2,6,2,1}; compare reduced chi^2.
Edge cusps at +-1 are handled correctly (one-sided), so the +-1 and +-1/2 weights are now reliable.
  usage: su2_bt_linkhist_mckernel.py <file_or_dir> ...
"""
import sys, glob, os, re
import numpy as np
from scipy.optimize import least_squares

X2T = np.array([-1.0, -0.5, 0.0, 0.5, 1.0])
TH = np.arccos(np.clip(X2T, -1, 1))
W_2T = np.array([1, 8, 6, 8, 1.]); W_Q12 = np.array([1, 2, 6, 2, 1.])
NB = 300
EDGES = np.linspace(-1, 1, NB + 1)
XC = 0.5 * (EDGES[1:] + EDGES[:-1])
DX = XC[1] - XC[0]

rng = np.random.default_rng(20260711)     # fixed base samples -> smooth in sigma
NMC = 400000
Z = rng.standard_normal((NMC, 3))          # unit isotropic xi
ZR = np.sqrt(np.sum(Z**2, axis=1))         # |xi| (unit)
ZZ = Z[:, 2]                               # xi_z (unit)

def kernel(theta, sigma):
    xi = sigma * ZR                        # |xi| scaled
    # x = cos th cos(xi/2) - sin th sin(xi/2) (xi_z/|xi|); xi_z/|xi| = ZZ/ZR (scale-invariant)
    x = np.cos(theta) * np.cos(xi / 2) - np.sin(theta) * np.sin(xi / 2) * (ZZ / ZR)
    h, _ = np.histogram(x, bins=EDGES, density=True)
    return h

def load(fn):
    x, d = [], []; kap = beta = np.nan
    for ln in open(fn):
        if ln.startswith('#'):
            m = re.search(r'kappa=([\d.]+) beta=([\d.]+)', ln)
            if m: kap, beta = float(m.group(1)), float(m.group(2))
            continue
        p = ln.split()
        if len(p) >= 3: x.append(float(p[0])); d.append(float(p[2]))
    return kap, beta, np.array(x), np.array(d)

def rebin(x, d):
    # interpolate the file histogram onto XC
    return np.interp(XC, x, d)

def model(n, sigma, c0):
    return sum(n[i] * kernel(TH[i], sigma) for i in range(5)) + c0

def fit_free(d):
    def resid(p): return model(p[:5], p[5], p[6]) - d
    p0 = [0.05, 0.33, 0.25, 0.33, 0.05, 0.35, 0.02]
    r = least_squares(resid, p0, bounds=([0]*5 + [0.05, 0], [5]*5 + [1.5, 1.0]), max_nfev=8000)
    return r.x[:5], r.x[5], r.x[6], np.sum(r.fun**2) / max(1, len(d) - 7)

def fit_locked(d, W):
    def resid(p): return model(p[0] * W, p[1], p[2]) - d
    r = least_squares(resid, [0.05, 0.35, 0.02], bounds=([0, 0.05, 0], [3, 1.5, 1.0]), max_nfev=8000)
    return np.sum(r.fun**2) / max(1, len(d) - 3)

files = []
for a in sys.argv[1:]:
    files += glob.glob(os.path.join(a, 'link_*.dat')) if os.path.isdir(a) else [a]
files = sorted(files, key=lambda f: (float(re.search(r'_k([\d.]+)_', f).group(1)),
                                     float(re.search(r'_b([\d.]+?)[._]', f).group(1))))
print("PRECISION weights (physical MC kernel; weights normalized so w(0)=6 as in 2T):")
print(f"{'kap':>4} {'beta':>4} {'L':>2} | {'w(-1)':>6} {'w(-1/2)':>7} {'w(0)':>5} {'w(1/2)':>7} {'w(1)':>6} | "
      f"{'sigma':>5} | {'chi2_free':>9} {'chi2_2T':>8} {'chi2_Q12':>8} | verdict")
print(f"{'2T':>11} | {1:>6} {8:>7} {6:>5} {8:>7} {1:>6} |")
print(f"{'Q12':>11} | {1:>6} {2:>7} {6:>5} {2:>7} {1:>6} |")
print("-" * 108)
agg = []
for fn in files:
    kap, beta, x, d = load(fn)
    if len(x) < 40: continue
    L = int(re.search(r'_L(\d+)_', fn).group(1))
    dd = rebin(x, d)
    n, sig, c0, c2f = fit_free(dd)
    c2_2T = fit_locked(dd, W_2T); c2_Q = fit_locked(dd, W_Q12)
    nn = n / n[2] * 6.0 if n[2] > 1e-6 else n
    verdict = '2T' if c2_2T < c2_Q * 0.7 else ('Q12' if c2_Q < c2_2T * 0.7 else '?')
    print(f"{kap:>4.0f} {beta:>4.2f} {L:>2} | {nn[0]:>6.2f} {nn[1]:>7.2f} {nn[2]:>5.2f} {nn[3]:>7.2f} "
          f"{nn[4]:>6.2f} | {sig:>5.3f} | {c2f:>9.2e} {c2_2T:>8.1e} {c2_Q:>8.1e} | {verdict}")
    agg.append(nn)
if agg:
    m = np.mean(agg, axis=0); s = np.std(agg, axis=0)
    print("-" * 108)
    print(f"{'MEAN':>11} | " + " ".join(f"{m[i]:.2f}±{s[i]:.2f}" for i in range(5)) + "   (2T target 1,8,6,8,1)")
