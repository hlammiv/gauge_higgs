#!/usr/bin/env python3
"""Pure-H beta_c by free-energy matching: ti_pure.py <group> <L> <beta*> <beta0> <sweeps> [threads] [seed]. Exact ends: F(0)=0, F(inf)=-3 ln|H|. Same quadrature as ti_betac.py (18 nodes).
Blind rule: S1080 runs only if docs/stage7_blind_result2.md is committed."""
import numpy as np, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
g, L, bs, b0, sw = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), sys.argv[5]; nt = int(sys.argv[6]) if len(sys.argv) > 6 else 13; s0 = int(sys.argv[7]) if len(sys.argv) > 7 else 1
if g in ("S108", "S180", "S216", "S504", "S648") and not os.path.exists(f"docs/stage15_blind_{g}.md"): sys.exit("blind value for this group not committed yet")
if g == "2O" and not (os.path.exists("docs/stage12_blind_result.md") or os.environ.get("BLIND_COMMITTED")): sys.exit("blind 2O value not committed yet")
if g == "S1080" and not (os.path.exists("docs/stage7_blind_result2.md") or os.environ.get("BLIND_COMMITTED")): sys.exit("second blind value not committed yet")
H = {"2T": 24, "2O": 48, "2I": 120, "S108": 108, "S180": 180, "S504": 504, "S216": 216, "S648": 648, "S1080": 1080}[g]; exe = "build/orbit_mixed_su3" if g[0] == "S" else "build/orbit_mixed_w"; x, w = np.polynomial.legendre.leggauss(18); lo = (bs*(x+1)/2, w*bs/2); hi = (bs+(b0-bs)*(x+1)/2, w*(b0-bs)/2)
def run(a):
    b, st, sd = a; r = subprocess.run(["nice", "-n", "19", exe, g, L, L, "1", "0", f"{b:.8f}", "400", sw, str(1000*s0+sd)], env=dict(os.environ, OM_PURE="1", OM_FREE="1", OM_START=st, OMP_NUM_THREADS="1"), capture_output=True, text=True).stdout.split("\n")[1].split(); return 6*(1-float(r[8])), 6*float(r[9])
J = [(b, "hot", i) for i, b in enumerate(lo[0])]+[(b, "cold", i+50) for i, b in enumerate(hi[0])]+[(bs, "hot", 98), (bs, "cold", 99)]
with ThreadPoolExecutor(nt) as p: R = np.array(list(p.map(run, J)))
W = np.r_[lo[1], hi[1]]; I = W@R[:36, 0]; s = np.sqrt(W**2@R[:36, 1]**2); D = R[36, 0]-R[37, 0]; t = 3*np.log(H); print("a_dis", np.round(R[:18, 0], 4)); print("a_ord", np.round(R[18:36, 0], 4))
print(f"betastar={bs} beta0={b0} sweeps={sw}\npure {g} L={L} I={I:.6f}({s:.6f}) 3ln|H|={t:.6f} DeltaE={D:.4f} beta_c={bs+(t-I)/D:.5f}({s/D:.5f})")
