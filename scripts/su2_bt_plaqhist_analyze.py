#!/usr/bin/env python3
"""Analyze the plaquette half-trace histograms (F1/F2 group-ID leg): does rho(x) collapse onto
the 2T spikes {-1,-1/2,0,+1/2,+1}? Report the mass at each 2T value, the OFF-spike gap weight
w_gap (the sharpening order parameter, ->0 as kappa->inf), and the discriminating checks:
  +-1/2 present? (2T vs Q8) ;  mass at +-0.7071 (2O)? +-0.309/+-0.809 (2I)? +-0.866 (Dic6)?
"""
import sys, glob, os, re
import numpy as np

TWOT = np.array([-1.0, -0.5, 0.0, 0.5, 1.0])
FORBID = {'2O(+-0.7071)': [-0.7071, 0.7071], '2I(+-0.309)': [-0.309, 0.309],
          '2I(+-0.809)': [-0.809, 0.809], 'Dic6(+-0.866)': [-0.866, 0.866]}
DELTA = 0.05   # half-window around a spike

def load(fn):
    x, dens = [], []
    kap = beta = np.nan
    for ln in open(fn):
        if ln.startswith('#'):
            m = re.search(r'kappa=([\d.]+) beta=([\d.]+)', ln)
            if m: kap, beta = float(m.group(1)), float(m.group(2))
            continue
        p = ln.split()
        if len(p) >= 3:
            x.append(float(p[0])); dens.append(float(p[2]))
    x, dens = np.array(x), np.array(dens)
    dx = x[1]-x[0] if len(x) > 1 else 1.0
    return kap, beta, x, dens, dx

def massnear(x, dens, dx, c, d=DELTA):
    m = np.abs(x-c) <= d
    return float(np.sum(dens[m])*dx)

d = sys.argv[1] if len(sys.argv) > 1 else 'su2_bt_B/plaqhist'
files = sorted(glob.glob(os.path.join(d, 'ph_*.dat')), key=lambda f:(-_k(f) if (_k:=lambda s:float(re.search(r'_k([\d.]+)_',s).group(1)))(f) else 0))
files = sorted(glob.glob(os.path.join(d, 'ph_*.dat')))
print(f"{'kappa':>5} {'beta':>5} | {'-1':>6} {'-1/2':>6} {'0':>6} {'+1/2':>6} {'+1':>6} | {'w_gap':>6} | {'+-1/2?':>7} | forbidden lines present")
print("-"*95)
rows=[]
for fn in files:
    kap, beta, x, dens, dx = load(fn)
    if len(x) < 10: continue
    spikes = {c: massnear(x, dens, dx, c) for c in TWOT}
    onspike = sum(spikes.values())
    wgap = max(0.0, 1.0 - onspike)                      # weight OFF the 5 2T lines
    half = spikes[-0.5]+spikes[0.5]
    forb = []
    for name, cs in FORBID.items():
        mm = sum(massnear(x, dens, dx, c) for c in cs)
        if mm > 0.02: forb.append(f"{name}={mm:.3f}")
    tag = 'YES' if half > 0.05 else 'no(Q8?)'
    print(f"{kap:>5.1f} {beta:>5.2f} | {spikes[-1]:>6.3f} {spikes[-0.5]:>6.3f} {spikes[0]:>6.3f} "
          f"{spikes[0.5]:>6.3f} {spikes[1]:>6.3f} | {wgap:>6.3f} | {tag:>7} | {', '.join(forb) if forb else '(none)'}")
    rows.append((kap, beta, half, wgap))
print("\nTARGET 2T (Haar): -1:0.042  -1/2:0.333  0:0.250  +1/2:0.333  +1:0.042   w_gap->0")
print("Q8 would show: -1,0,+1 only (NO +-1/2).   w_gap shrinking with kappa = links localizing onto the group.")
