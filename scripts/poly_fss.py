#!/usr/bin/env python3
"""Deconfinement from loopact OC_POLY runs: susceptibility chi = V3(<|P|^2>-<|P|>^2), all strengths of one lattice combined (multi-histogram, weights exp(s E)), jackknife over 12 blocks; peak s_c -> b (12^4 table at T = 0) against the known SU(N) transition.
poly_fss.py [stage dir] <group> ... ; files D_<group>_<Ls>x<Nt>_<s>[_<c|r><seed>].out, c = started from a deconfined lattice. PF_SKIP=.4 drops that part of every run; PF_LAT=24x8 selects one lattice."""
import sys, glob, re, os, numpy as np
D = sys.argv[1]; REF = {2: {4: 2.2986, 5: 2.37136, 6: 2.4271, 8: 2.5090}, 3: {4: 5.69236, 5: 5.8000, 6: 5.8941, 8: 6.0625}}   # infinite volume, Lucini-Teper-Wenger hep-lat/0307017 (checked 12-25, T = 8 12-27)
T0 = {"2T": "stage30/TT12_{}.out", "2O": "stage30/PW12_2O_{}.out", "2I": "stage30/PW12_2I_{}.out", "S108": "stage29/HN12_k6_{}.out", "S216": None, "S648": None, "S1080": None}
import subprocess
def bmap(g):
    F = {"S216": ["stage29/TW_S216_*_L12.out", "stage31/B_S216_*.out"], "S648": ["stage31/BL_S648_*.out", "stage33/BL_S648_*.out"], "S108": ["stage31/BL_S108_*.out"], "S1080": ["stage29/TW_S1080_*_L12.out", "stage31/B_S1080_*.out", "stage34/BL_S1080_*.out"], "S216n": ["stage36/V_hot12_*.out"], "S216p": ["stage39/R_P4_hot12_*.out", "stage41/M_S216_*.out"], "S648p": ["stage39/U_S648_hot12_*.out", "stage41/M_S648_*.out"], "S1080p": ["stage39/U_S1080_hot12_*.out", "stage41/M_S1080_*.out"]}.get(g) or [T0[g].format("*"), f"stage31/B_{g}_*.out"]
    R = []
    for f in sorted(sum(map(glob.glob, F), [])):
        t = open(f).read()
        if "LOOP 9" not in t: continue
        m = re.search(r"beta=(\S+) c=(\S+)", t); s = float(m[1])*(float(m[2]) if g in ("2O", "2I") else 1); o = subprocess.run([sys.executable, "scripts/loopact_beq.py", f], capture_output=True, text=True).stdout; b = re.findall(r"b ([\d.]+)\(([\d.]+)\)", o); R.append((s, float(b[0][0]), float(b[1][0]), float(b[0][1])))
    return np.array(sorted(R))
F0 = ()
def wham(E, S, n):
    global F0; f = F0 if len(F0) == len(S) else np.zeros(len(S)); e = np.concatenate(E); e0 = e.mean(); e = e-e0
    for _ in range(400):
        d = np.logaddexp.reduce(np.log(n)[:, None]+f[:, None]+np.outer(S-S.mean(), e), axis=0); g = -np.array([np.logaddexp.reduce((s-S.mean())*e-d) for s in S]); g -= g[0]
        if np.abs(g-f).max() < 1e-4: break
        f = g
    F0 = g; return e, d, S.mean()
def peak(runs, S, grid, V):
    E = [r[:, 2] for r in runs]; n = np.array([len(x) for x in E], float); P = np.concatenate([np.hypot(r[:, 0], r[:, 1]) for r in runs]); e, d, s0 = wham(E, S, n); c = []
    for s in grid: w = (s-s0)*e-d; w = np.exp(w-w.max()); w /= w.sum(); c.append(V*(w@P**2-(w@P)**2))
    return np.array(c)
if __name__ == "__main__":
  for g in sys.argv[2:]:
    N = 2 if g[0] == "2" else 3; M = bmap(g); X = {}
    for f in glob.glob(f"{D}/D_{g}_*.out"):
        if not os.path.exists(f[:-3]+"done") or os.environ.get("PF_LAT", "") not in f: continue
        m = re.match(rf"D_{g}_(\d+)x(\d+)_([\d.]+?)(_[rc]\d+)?(_p\d+)?\.out", os.path.basename(f))
        if m[5] and m[5] != "_p1": continue   # later parts are joined to _p1 below
        r = np.array([l.split()[1:] for q in ([f] if not m[5] else [q for q in sorted(glob.glob(f[:-5]+"*.out")) if os.path.exists(q[:-3]+"done")]) for l in open(q) if l.startswith("PL")], float)
        r = r[int(float(os.environ.get("PF_SKIP", 0))*len(r)):]
        if len(r) > 200: X.setdefault((int(m[2]), int(m[1])), {}).setdefault(float(m[3]), []).append(r)
    for (nt, ls), R in sorted(X.items()):
        S = np.array(sorted(R)); F0 = (); runs = [np.concatenate(R[s]) for s in S]; V = ls**3; print(f"{g} {ls}^3x{nt}")
        for s, r in zip(S, runs):
            a = np.hypot(r[:, 0], r[:, 1]); B = np.array_split(a, 12); print(f"   s {s:<6} b {np.interp(s, M[:, 0], M[:, 1]):.3f}  <|P|> {a.mean():.4f}({np.std([x.mean() for x in B])/12**.5:.4f})  chi {V*a.var():.3f}  halves {a[:len(a)//2].mean():.4f} {a[len(a)//2:].mean():.4f}")
        if len(S) < 3: continue
        G = np.linspace(S[0], S[-1], 61); full = peak(runs, S, G, V); sc = G[full.argmax()]; jk = []
        for k in range(12): q = peak([np.concatenate([b for i, b in enumerate(np.array_split(r, 12)) if i != k]) for r in runs], S, G, V); jk.append(G[q.argmax()])
        es = (11*np.var(jk))**.5; b2, b3 = (np.interp(sc, M[:, 0], M[:, i]) for i in (1, 2)); sl = (np.interp(sc+.005, M[:, 0], M[:, 1])-np.interp(sc-.005, M[:, 0], M[:, 1]))/.01; edge = " AT THE EDGE" if sc in (G[0], G[-1]) else ""; out = "" if M[0, 0] <= sc <= M[-1, 0] else " OUTSIDE b TABLE"
        print(f"   => peak s_c {sc:.4f}({es:.4f}) chi {full.max():.3f}  b {b2:.3f}/{b3:.3f} ({abs(sl)*es:.3f})  known {REF[N].get(nt)}  diff {100*(b2/REF[N][nt]-1):+.1f} %{edge}{out}")
