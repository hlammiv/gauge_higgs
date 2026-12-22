#!/usr/bin/env python3
"""Calibration of the free-energy matching locator on PURE 2T (already unblinded; beta_c = 2.15471(10)). Exact ends: Z(0)=1, Z(inf) = |Hom|/|H| |H|^(-3V).
Equal bulk free energy (the |Hom|/|H| factor dropped, as in the multicanonical weight): int_0^bc a_dis + int_bc^inf a_ord = 3 ln|H|, a = <A>/V = 6(1-plaq)."""
import numpy as np, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
L, bs = sys.argv[1], 2.15; x, w = np.polynomial.legendre.leggauss(14); lo = (bs*(x+1)/2, w*bs/2); B = 9.0; hi = (bs+(B-bs)*(x+1)/2, w*(B-bs)/2)
def run(a):
    b, st, sd = a; e = dict(os.environ, OM_PURE="1", OM_FREE="1", OM_START=st, OMP_NUM_THREADS="1")
    r = subprocess.run(["nice", "-n", "19", "build/orbit_mixed_v", "2T", L, L, "1", "0", f"{b:.8f}", "400", sys.argv[2], str(sd)], env=e, capture_output=True, text=True).stdout.split("\n")[1].split(); return 6*(1-float(r[8])), 6*float(r[9])
J = [(b, "hot", i+1) for i, b in enumerate(lo[0])] + [(b, "cold", i+51) for i, b in enumerate(hi[0])] + [(bs, "hot", 98), (bs, "cold", 99)]
with ThreadPoolExecutor(13) as p: R = np.array(list(p.map(run, J)))
W = np.r_[lo[1], hi[1]]; I = W@R[:28, 0]; s = np.sqrt((W**2)@R[:28, 1]**2); D = R[28, 0]-R[29, 0]
print(f"L={L} I={I:.6f}({s:.6f}) target={3*np.log(24):.6f} tail beyond {B}: a={R[27,0]:.1e} DeltaE={D:.4f}  beta_c={bs+(3*np.log(24)-I)/D:.5f}({s/D:.5f})")
