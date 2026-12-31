#!/usr/bin/env python3
"""vacuum_search.py <2T|2O|2I|S108|S216|S648|S1080> [descents=300]: SU(N)-symmetric quartic potentials on |phi| = 1 whose lowest point is the orbit of the H singlet (stage 46 A). Needs the private module gmlib (quartic channels of an irrep); its folder is given by GMLIB_DIR.
1. zero test: V0 = sum of the channels V_k that vanish at the singlet: V0 >= 0 and V0 = 0 there, so the singlet is a global minimum by construction; descents show whether it is the only one.
2. if descents end elsewhere: couplings f >= 0 sampled, kept if no descent goes below the singlet, best = largest share of descents that reach its orbit; then checked with new descents.
Same orbit = same values of all quartic channels and same gauge mass matrix eigenvalues (1e-5); the sign of phi (real) and the U(1) phase (complex) are not distinguished."""
import sys, os, glob, json, numpy as np
B = os.path.abspath(os.environ["GMLIB_DIR"]); sys.path.insert(0, B+"/globalmin"); sys.dont_write_bytecode = True; import gmlib as g
name = sys.argv[1]; nd = int(sys.argv[2]) if len(sys.argv) > 2 else 300; key = {"2T": "BT", "2O": "BO", "2I": "BI"}.get(name, name)
if not os.path.exists(f"{g.CACHE}/case_{key}.npz"): g.CACHE = B+"/strings3/cache_gm" if os.path.exists(f"{B}/strings3/cache_gm/case_{key}.npz") else os.path.abspath("stage46/cache")
c = g.Case(key); rng = np.random.default_rng(46); lab = [str(x) for x, l in zip(c.c2s, c.live) if l]; mB = c.gauge_eigs(c.xB)
same = lambda x: np.abs(c.chan(x)-c.VB).max() < 1e-5 and np.abs(c.gauge_eigs(x)-mB).max() < 1e-4*mB.max()
def go(f, n, r):
    K = c.Kmat(f); v0 = f@c.VB; hit = low = 0; oth = []
    for _ in range(n):
        v, x, *_ = c.minimise(K, c.rand(r), gtol=1e-8, maxiter=1500); h = bool(same(x)); hit += h; low += bool(v < v0-1e-7)
        if not h: oth.append(v-v0)
    return hit, low, min(oth) if oth else None, v0
z = c.VB < 1e-10; print(name, "C2 of the channels", lab, "V_k at the singlet", np.round(c.VB, 5).tolist(), flush=True); res = {}
if z.any():
    f = z*1.; h, l, o, v0 = go(f, nd if name != "S648" else min(nd, 60), rng); print(f"{name} zero channels {[a for a, b in zip(lab, z) if b]}: {h} of {nd if name != 'S648' else min(nd, 60)} descents reach the H orbit, next minimum at V = {o}", flush=True); res["zero"] = [f.tolist(), h, o]
json.dump(res, open(f"stage46/vac_{name}.json", "w"))
if not res.get("zero") or res["zero"][1] < .999*min(nd, 60 if name == "S648" else nd):
    best = []; n1 = int(os.environ.get("VS_N", 60)); m = 12 if name != "S648" else 6
    for i in range(n1):
        f = rng.dirichlet(np.ones(c.K)*(.5 if i % 2 else 1)); ev = c.sphere_spectrum(f, c.xB)[0] if name != "S648" else [1.]
        if min(ev) < 1e-6: continue
        h, l, o, v0 = go(f, m, rng); l or best.append((h, o or 0., f.tolist()))
    best.sort(key=lambda q: (-q[0], -q[1]))
    if best:
        f = np.array(best[0][2]); h, l, o, v0 = go(f, min(nd, 60) if name == "S648" else nd, np.random.default_rng(47)); print(f"{name} best of {n1} samples ({len(best)} without lower minimum), f {np.round(f, 3).tolist()}: {h} of {min(nd, 60) if name == 'S648' else nd} reach the H orbit, {l} lower, next minimum {o} above", flush=True); res["sampled"] = [f.tolist(), h, l, o]
    json.dump(res, open(f"stage46/vac_{name}.json", "w"))
