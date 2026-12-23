#!/usr/bin/env python3
"""Low-kappa freezing line of S108, S216, S648 on 6^4 (stage 18). beta0 = 22 units: kappa integral from a spline through the 25 dense nodes (stage18n), error = statistics and spline through every second node.
Units at the beta0 of stage 15 (6, 6.5, 8): global fit with the stage-15 values (global_analyze.py on linked files). The gap at beta* is taken constant unless gap files stage18/gap_<G>_L6_k<k>_b<b>_{hot,cold}.out exist."""
# LL=8 in the environment: the 8^4 repeat (stage19, stage19n)
import re, os, glob, subprocess, tempfile, numpy as np
from scipy.interpolate import CubicSpline
from beta_integral import correction   # crossover-resolved beta integral
L = int(os.environ.get('LL', 6)); S = 'stage18' if L == 6 else 'stage19'; N, dG = 3, 8; C2 = {"S108": 8, "S216": 12, "S648": 15}; H = {"S108": 108, "S216": 216, "S648": 648}; B0 = {"S108": "6", "S216": "6.5", "S648": "8"}
c = 2*np.sin(np.pi*np.arange(L)/L); k2 = (c[:, None, None, None]**2+c[None, :, None, None]**2+c[None, None, :, None]**2+c[None, None, None, :]**2).ravel()
e6 = lambda f: 6*(1-float(open(f).read().split("\n")[1].split()[8]))
def unit(f): s = open(f).read(); m = re.search(r"I=([\d.]+)\(([\d.]+)\).*DeltaE=([\d.]+)", s); c, e, _ = correction(s, L); return float(m[1])+c, np.hypot(float(m[2]), e), float(m[3]), float(re.search(r"betastar=([\d.]+)", s)[1])
def solve(g, k, R, D, bs):   # int_0^x gap = R
    x = R/D; G = sorted(glob.glob(f"{S}/gap_{g}_L{L}_k{k:g}_b*_hot.out")); G = [f for f in G if os.path.exists(f.replace("hot.out", "cold.done")) and os.path.exists(f[:-4]+".done")]
    if not G: return bs+x, D, "" if abs(x) < .01*bs else "NEEDS GAP"
    b = [0]+[float(re.search(r"_b([\d.]+)_hot", f)[1])-bs for f in G]; y = [D]+[e6(f)-e6(f.replace("hot", "cold")) for f in G]; P = np.polyfit(b, y, min(2, len(G))); Q = np.polyint(P)
    for _ in range(60): x -= (np.polyval(Q, x)-R)/np.polyval(P, x)
    return bs+x, np.polyval(P, x), "gap measured " + str(dict(zip(np.round(np.array(b)+bs, 3).tolist(), np.round(y, 3).tolist())))
if __name__ == "__main__":
    for g in C2:
        t = 3*np.log(H[g]); q = k2*22*dG/(4*N*C2[g]); X = []
        for f in glob.glob(f"{S}n/n_{g}_L{L}_b22_u*_ord.out"):
            if not (os.path.exists(f[:-4]+".done") and os.path.exists(f.replace("ord.out", "dis.done"))): continue
            u = float(re.search(r"_u([\d.]+)_", f)[1]); o, z = [open(a).read().split("\n")[1].split() for a in (f, f.replace("ord", "dis"))]; X.append((u, 8*(float(o[13])-float(z[13]))/u**2-1.5*dG*(q/(1+q*u)).mean(), 8*np.hypot(float(o[14]), float(z[14]))/u**2))
        if not X: X = [(.02, 0, 1), (.5, 0, 1)]
        X = np.vstack([[0, 0, 1e-9], sorted(X)]); print(g, len(X)-1, "nodes; f - Gaussian:", X[::4, 1].round(3)); sp = lambda Z, k: CubicSpline(Z[:, 0], Z[:, 1]).integrate(0, 1/k); rg = np.random.default_rng(1)
        for f in sorted(glob.glob(f"{S}/{g}_L{L}_b22_k*.out"), key=lambda f: float(re.search(r"_k([\d.]+)\.out", f)[1])):
            if not os.path.exists(f[:-4]+".done"): continue
            k = float(re.search(r"_k([\d.]+)\.out", f)[1]); I, sI, D, bs = unit(f); K = 1.5*dG*np.log1p(q/k).mean()+sp(X, k); s = np.std([sp(np.c_[X[:, 0], X[:, 1]+X[:, 2]*rg.normal(size=len(X))], k) for _ in range(200)]); h = abs(sp(X, k)-sp(np.vstack([X[::2], X[-1:]]) if len(X) % 2 == 0 else X[::2], k))
            b, sl, note = solve(g, k, t+K-I, D, bs); print(f"{g} kappa={k:g} K={K:.4f}({s:.4f},{h:.4f}) I={I:.4f}({sI:.4f}) beta*={bs} DeltaE={D:.3f} beta_c={b:.4f}({np.sqrt(sI**2+s**2+h**2)/sl:.4f}) {note}")
        with tempfile.TemporaryDirectory() as T:
            for f in glob.glob(f"stage15/{g}_L{L}_k*.out")+glob.glob(f"{S}/{g}_L{L}_b{B0[g]}_k*.out"):
                if os.path.exists(f[:-4]+".done"): n = re.sub(r"_b[\d.]+_k", "_k", os.path.basename(f)); os.symlink(os.path.abspath(f), f"{T}/{n}"); open(f"{T}/{n[:-4]}.done", "w").close()
            out = subprocess.run(["python3", "scripts/global_analyze.py", g, T, g, B0[g]], capture_output=True, text=True).stdout
        print("\n".join(l for l in out.split("\n") if "integrand" in l or "jump" in l))
        for l in out.split("\n"):
            m = re.search(r"kappa=([\d.]+) +K=([\d.]+)\(([\d.]+),([\d.]+)\)", l)
            if m and float(m[1]) < 10:
                k, K, s, h = map(float, m.groups()); fs = [f"{S}/{g}_L{L}_b{B0[g]}_k{k:g}.out", f"stage15/{g}_L{L}_k{k:g}.out"]; I, sI, D, bs = unit(next(f for f in fs if os.path.exists(f))); b, sl, note = solve(g, k, t+K-I, D, bs); print(f"{g} kappa={k:g} K={K:.4f}({s:.4f},{h:.4f}) I={I:.4f}({sI:.4f}) beta*={bs} DeltaE={D:.3f} beta_c={b:.4f}({np.sqrt(sI**2+s**2+h**2)/sl:.4f}) {note}")
