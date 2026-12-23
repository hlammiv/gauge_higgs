#!/usr/bin/env python3
"""Dense nodes in u = 1/kappa' for the kappa integral at beta0 = 22 (job list): <W> at beta0 (ordered) and at beta = 0"""
import numpy as np
n = 0
for g in ("S108", "S216", "S648"):
    for u in np.linspace(.02, .5, 25):
        for b, t in ((22, "ord"), (0, "dis")): n += 1; print(f"n_{g}_L6_b22_u{u:.3f}_{t}|1|OM_FREE=1 OM_START=cold OM_WEV=2 build/orbit_mixed_su3 {g} 6 6 {1/u:.8f} 0 {b} 400 4000 {170000+n}")
