#!/usr/bin/env python3
"""beta_c by matching free energies of the two phases, orbit-locked model. NO pure-H simulation is used.
  ti_betac.py <2T|2O|2I|S108|S180|S216|S504|S648|S1080> <L> <kappa> <beta*> <beta0> <sweeps> [threads=13] [seed=1]
F = lnZ/V - 4 ln z1(kappa) (z1 = one-link integral). Disordered: F(0) = 0 exactly. Ordered: F = -3 ln|H| at beta=kappa=inf (|Hom|/|H| dropped: equal bulk free energy;
at finite beta0 the pure-H corrections are exp(-6 beta0 (1-Re chi/N)) and must be negligible). From there, at beta0, down in kappa: dF/dkappa = 8 (<W> - w1), w1 = <W> at beta=0.
  int_0^bc a_dis + int_bc^beta0 a_ord = 3 ln|H| + int_kappa^inf 8 (<W>_beta0 - w1) dkappa',  a = <A>/V = 6 (1-plaq)
Both branches must stay in their phase; beta* only has to lie inside the two-phase interval. Prints every point."""
import numpy as np, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
g, L, k = sys.argv[1], sys.argv[2], float(sys.argv[3]); bs, b0, sw = float(sys.argv[4]), float(sys.argv[5]), sys.argv[6]; nt = int(sys.argv[7]) if len(sys.argv) > 7 else 13; s0 = int(sys.argv[8]) if len(sys.argv) > 8 else 1
H = {"2T": 24, "2O": 48, "2I": 120, "S108": 108, "S180": 180, "S504": 504, "S216": 216, "S648": 648, "S1080": 1080}[g]; exe = "build/orbit_mixed_su3" if g[0] == "S" else "build/orbit_mixed_w"
N, dG, C2 = {"2T": (2, 3, 12), "2O": (2, 3, 20), "2I": (2, 3, 42), "S108": (3, 8, 8), "S180": (3, 8, 15), "S504": (3, 8, 18), "S216": (3, 8, 12), "S648": (3, 8, 15), "S1080": (3, 8, 18)}[g]
gap, ng = {"2T": (.5, 8), "2O": (1-2**-.5, 6), "2I": (1-np.cos(np.pi/5), 12), "S108": (2/3, 18), "S180": (.460655, 12), "S504": (.534785, 48), "S216": (2/3, 54), "S648": (.43142, 24), "S1080": ((3-1.618034)/3, 72)}[g]; cor = 4*ng*np.exp(-6*b0*gap); assert cor < 1e-5, f"beta0 too small: pure-H correction {cor:.1e}"
nb, nk = int(os.environ.get('TI_NB', 14)), 8; ksw = os.environ.get('TI_KSW', sw);   # nodes in beta; sweeps for the kappa integral
x, w = np.polynomial.legendre.leggauss(nb); lo = (bs*(x+1)/2, w*bs/2); hi = (bs+(b0-bs)*(x+1)/2, w*(b0-bs)/2)
u = np.linspace(.3, 1, nk)/k
def run(a):
    kk, b, st, wev, sd = a; e = dict(os.environ, OM_FREE="1", OM_START=st, OM_WEV=str(wev), OMP_NUM_THREADS="1"); e.pop("OM_PURE", None)
    r = subprocess.run(["nice", "-n", "19", exe, g, L, L, f"{kk:.8f}", "0", f"{b:.8f}", "400", ksw if wev == 2 else sw, str(1000*s0+sd)], env=e, capture_output=True, text=True).stdout.split("\n")[1].split()
    return 6*(1-float(r[8])), 6*float(r[9]), float(r[13]), float(r[14])
dis = lambda b: "gauge" if g[0] == "S" and b > 8 else "hot"   # SU(3) hot starts trap flux above beta ~ 18
J = [(k, b, dis(b), 50, i) for i, b in enumerate(lo[0])] + [(k, b, "cold", 50, i+50) for i, b in enumerate(hi[0])] + [(k, bs, dis(bs), 50, 98), (k, bs, "cold", 50, 99)] + [(1/v, b0, "cold", 2, 100+i) for i, v in enumerate(u)] + [(1/v, 0, "cold", 2, 120+i) for i, v in enumerate(u)]
with ThreadPoolExecutor(nt) as p: R = np.array(list(p.map(run, J)))
W = np.r_[lo[1], hi[1]]; n = 2*nb; I, sI = W@R[:n, 0], np.sqrt(W**2@R[:n, 1]**2); D = R[n, 0]-R[n+1, 0]; o, z = R[n+2:n+2+nk], R[n+2+nk:]
t = 3*np.log(H); c = 2*np.sin(np.pi*np.arange(int(L))/int(L)); k2 = (c[:, None, None, None]**2+c[None, :, None, None]**2+c[None, None, :, None]**2+c[None, None, None, :]**2).ravel()
q = k2*b0*dG/(4*N*C2) if g != "S180" else np.concatenate([k2*b0/(4*N*c) for c in [.9]*5+[3.5]*3])   # S180: stiffness <T_a^2> is .9 (5 directions) and 3.5 (3), not C2/dG
#                                                         # Gaussian links: r = q/kappa'; <W>-w1 = (3 dG/16) u <r/(1+r)>
f = 8*(o[:, 2]-z[:, 2])/u**2; sf = 8*np.hypot(o[:, 3], z[:, 3])/u**2; fG = np.array([1.5*dG*(q/(1+q*v)).mean() for v in u]); KG = 1.5*dG*np.log1p(q/k).mean()
def ki(m):   # remainder vanishes at u = 0: c1 u + ... + cm u^m, integrated exactly
    P = np.arange(1, m+1); A = u[:, None]**P; C = np.linalg.inv((A/sf[:, None]).T@(A/sf[:, None])); y = f-fG; h = C@(A/sf[:, None]).T@(y/sf); v = k**-(P+1.)/(P+1); return KG+v@h, np.sqrt(v@C@v), (((A@h-y)/sf)**2).sum()/(nk-m)
(K, sK, cK), (K1, s1, c1), (K3, s3, c3) = ki(2), ki(1), ki(3); print(f"K: Gaussian {KG:.5f}; +1 term {K1:.5f}({s1:.5f}) chi2/dof {c1:.1f}; +2 terms {K:.5f}({sK:.5f}) {cK:.1f}; +3 terms {K3:.5f}({s3:.5f}) {c3:.1f}")
print("a_dis", np.round(R[:nb, 0], 4)); print("a_ord", np.round(R[nb:n, 0], 4)); print("integrand/Gaussian", np.round(f/fG, 6), "+-", np.round(sf/fG, 6))
print(f"betastar={bs:.5f} beta0={b0:g} nb={nb} sweeps={sw} ksweeps={ksw}"); print(f"{g} L={L} kappa={k:g}  I={I:.5f}({sI:.5f}) 3ln|H|={t:.5f} K={K:.5f}({sK:.5f}) DeltaE={D:.4f}  beta_c={bs+(t+K-I)/D:.5f}({np.hypot(sI, sK)/D:.5f})")
