#!/usr/bin/env python3
"""Freezing kappa at fixed beta from half-and-half starts, orbit-locked SU(2) model (docs/stage46_plan.md B). No free energy, no pure-H input.
  half_bisect.py <2T|2O|2I> <L> <beta> <kappa_mid> <step> <n> <seed>        lattice L^3 x 2L
Every run starts disordered (random gauge transform of U = 1, no trapped flux) in one half of T and with U = 1 in the other; the favoured phase fills the box. Site rotations (OM_SITE=4) keep it fast at large beta.
1. n runs at spacing <step> around kappa_mid; the jump is the largest step of W (Higgs link energy) or P (spatial plaquette) above the median step, whichever is clearer against the noise; if it is the first or last interval, more points are added there.
2. that interval is halved 3 times: a run belongs to the side whose value (neighbours of the interval) is nearer. Runs stop early once 5 prints in a row (500 sweeps) lie within a quarter of the gap of one side."""
import subprocess, sys, os, numpy as np
g, L, b = sys.argv[1], int(sys.argv[2]), sys.argv[3]; k0, st, n, seed = sys.argv[4], float(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7]); T = 2*L; first, mx = (1000, 6000) if L <= 8 else (2000, 12000); c = 0; R = {}
if k0 == "auto":   # centre = mean of the finished 8^3x16 results for this point (waits for all 4)
    import glob, re, time
    while len(r := [float(m[1]) for f in glob.glob(f"stage46/hb_{g}_L8_b{b}_s*.out") if (m := re.search(rf"RESULT {g} 8 {re.escape(b)} ([\d.]+)", open(f).read()))]) < 4: time.sleep(60)
    k0 = np.mean(r); print(f"centre {k0:.5f} from {len(r)} runs at L=8", flush=True)
k0 = float(k0)
def run(k, side=None):   # returns mean W, P over the last 500 sweeps and their noise
    global c; c += 1; m = first if side is None else mx
    p = subprocess.Popen([os.environ.get("HB", "build/g/orbit_mixed_w"), g, str(L), str(T), f"{k:.6f}", "0", b, "200", str(m-200), str(1000*seed+c)], stderr=subprocess.PIPE, stdout=subprocess.DEVNULL, text=True, env=dict(os.environ, OM_FREE="1", OM_START="gslab", OM_WEV="1000", OM_TS="100", OM_SITE="4", OMP_NUM_THREADS="1"))
    a = []
    for l in p.stderr:
        v = np.array(l.split()[1:], float); a.append([v[:T].mean(), v[T:].mean()])
        if side is not None and len(a) >= 7:
            i, d, o = side; f = [(x[i]-d)/(o-d) for x in a[-5:]]
            if min(f) > .75 or max(f) < .25: p.terminate(); break
    p.wait(); a = np.array(a[-5:]); assert len(a) == 5, "program stopped early"; R[k] = (*a.mean(0), *(a.std(0, ddof=1)/5**.5)); print(f"k={k:.5f} W={R[k][0]:.4f}({R[k][2]:.4f}) P={R[k][1]:.5f}({R[k][3]:.5f})", flush=True); return R[k]
def jump():
    K = sorted(R); best = None
    for i in (0, 1):
        d = np.diff([R[k][i] for k in K]); s = np.median([R[k][2+i] for k in K])*2**.5; j = d.argmax(); z = (d[j]-np.median(d))/s
        if best is None or z > best[0]: best = (z, i, j)
    return K, *best
for j in range(n): run(k0+(j-(n-1)/2)*st)
while True:
    K, z, i, j = jump()
    if len(K) > n+12: break
    if j == 0: run(K[0]-st)
    elif j == len(K)-2: run(K[-1]+st)
    else: break
lo, hi = K[j], K[j+1]; d, o = R[lo][i], R[hi][i]; print(f"jump in {'WP'[i]} between {lo:.5f} and {hi:.5f}: {d:.4f} -> {o:.4f}, median step {np.median(np.diff([R[k][i] for k in K])):.4f}, significance {z:.1f}", flush=True)
for _ in range(3):
    m = (lo+hi)/2; x = run(m, (i, d, o))[i]
    if (x-d)/(o-d) > .5: hi = m
    else: lo = m
print(f"RESULT {g} {L} {b} {(lo+hi)/2:.5f} {(hi-lo)/2:.5f} {'WP'[i]} {o-d:.4f} {z:.1f} {seed}")
