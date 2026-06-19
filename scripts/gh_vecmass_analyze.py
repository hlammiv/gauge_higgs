#!/usr/bin/env python3
"""Parse gh_vecmass output -> gauge-boson mass m_V across (beta,kappa) / the 3 gauge phases. Reports
m_V(plateau) (cosh effective-mass + delete-1 jackknife) and m_V(SF) (structure-factor pole), plus the
plaquette (phase tag) and a crude OVERLAP/quality flag (C(1) magnitude). Tests whether the weak-coupling
and frozen-2T regions are MASSIVE (m_V finite) -- the expected confirmation that SU(2)->2T has NO genuine
massless Coulomb phase (2T discrete-nonabelian, no continuous residual).
  usage: gh_vecmass_analyze.py [dir=su2_bt_B/vecmass]
"""
import glob, re, sys, os

d = sys.argv[1] if len(sys.argv) > 1 else 'su2_bt_B/vecmass'
files = sorted(glob.glob(os.path.join(d, 'vm_*.out')))
if not files:
    print(f'no gh_vecmass output in {d}/  (run scripts/run_gh_vecmass.sh first)'); sys.exit(0)

def f1(t, pat, g=1):
    m = re.search(pat, t); return float(m.group(g)) if m else None

print(f'{"file":<26}{"beta":>5}{"kappa":>6}{"plaq":>8}{"m_V(plateau)":>18}{"m_V(SF)":>10}{"C(1)":>10}  note')
for f in files:
    t = open(f).read()
    b = f1(t, r'beta=([\d.]+)'); k = f1(t, r'kappa=([\d.]+)'); pl = f1(t, r'plaquette = ([\d.]+)')
    mpl = re.search(r'm_V\(plateau\)\s*(?:\[[^\]]*\])?\s*=\s*([\d.eE+-]+)\s*\+/-\s*([\d.eE+-]+)', t)
    msf = re.search(r'm_V\(SF\)[^=]*m_V\s*=\s*([\d.eE+-]+)', t) or re.search(r'm_V\(SF\)=([\d.eE+-]+)', t)
    c1 = f1(t, r'C\(1\)\s*=\s*([-\d.eE+]+)')                       # correlator at dt=1 (overlap proxy)
    mp = f'{float(mpl.group(1)):.4f}+/-{float(mpl.group(2)):.3f}' if mpl else 'NA'
    sf = f'{float(msf.group(1)):.4f}' if msf else 'NA'
    # phase tag from plaquette: frozen plaq~0.9+, confined plaq<0.7, weak-coupling between
    ph = 'frozen' if (pl and pl > 0.88) else 'confined' if (pl and pl < 0.7) else 'weak/mid'
    note = 'massive' if mpl and float(mpl.group(1)) > 3*float(mpl.group(2)) else 'inconclusive(low overlap?)'
    print(f'{os.path.basename(f):<26}{b or 0:>5.1f}{k or 0:>6.1f}{pl or 0:>8.3f}{mp:>18}{sf:>10}{c1 if c1 is not None else 0:>10.4g}  {ph}:{note}')
