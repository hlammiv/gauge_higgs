#!/usr/bin/env python3
"""P2: validate the 1D-B LLR matter axis (matter_local_B) against the CANONICAL truth.

The 1D-B LLR builds a2(b) = reconstructed microcanonical kappa_eff at matter hopping b=L_link (fixed beta).
The canonical truth is b(kappa) = <L_link>(kappa) from a plain frozen-HMC kappa-scan at the SAME beta.
VALIDATION: the LLR a2(b) must lie ON the canonical kappa<->b relation. The U(1) matter axis FAILED this
(a2 swung 6x around the true kappa despite a correct force) -- that is exactly what kills a 2D build.

We compare ONLY in single-phase (gauge non-bistable) regions: where the canonical hot & cold starts agree
in <L_link> (no gauge hysteresis). Near the freezing kappa the gauge is bistable -> <L_link> is branch-
dependent -> not a clean validation point (flagged, not used for pass/fail).

  usage: su2_llr_p2_validate.py [canon_dir=su2_bt_B/canon] [out.png]
Outputs PASS/FAIL per beta + a kappa-vs-b overlay (LLR a2(b) points vs canonical b(kappa) curves).
"""
import sys, os, glob, re
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

cdir = sys.argv[1] if len(sys.argv) > 1 else 'su2_bt_B/canon'
out  = sys.argv[2] if len(sys.argv) > 2 else 'su2_bt_B/su2_llr_p2_validate.png'

def grabf(t, pat):
    m = re.search(pat, t); return float(m.group(1)) if m else None

# ---- canonical: gx_b{beta}_k{kappa}_{start}.out -> (beta,start) -> sorted [(kappa,b,berr,plaq)] ----
canon = {}
for fn in sorted(glob.glob(os.path.join(cdir, 'gx_b*_k*_*.out'))):
    m = re.search(r'gx_b([\d.]+)_k([\d.]+)_(hot|cold)\.out', os.path.basename(fn))
    if not m: continue
    beta, kap, start = float(m.group(1)), float(m.group(2)), m.group(3)
    t = open(fn).read()
    b = grabf(t, r'L_link = ([\d.eE+-]+)'); be = grabf(t, r'L_link = [\d.eE+-]+ \+/- ([\d.eE+-]+)')
    pl = grabf(t, r'avg_plaquette = ([\d.eE+-]+)')
    if b is None: continue
    canon.setdefault((beta, start), []).append((kap, b, be or 0.0, pl))
for k in canon: canon[k].sort()

betas = sorted({b for (b, s) in canon})

# ---- LLR a2(b): gateB_L4_b{beta}_3b.out ----
def load_llr(beta):
    fn = f'su2_bt_B/gateB_L4_b{beta:.2f}_3b.out'
    if not os.path.exists(fn): return None
    rows = []
    for ln in open(fn):
        if ln.startswith('#'): continue
        p = ln.split()
        if len(p) >= 9: rows.append([float(x) for x in p[:9]])
    a = np.array(rows); seen = {}
    for r in a: seen[(round(r[0], 4), int(r[8]))] = r
    a = np.array(list(seen.values()))
    # use the ACHIEVED mean B (col 5 = meanB) as the x-coordinate, not the target b0 (col 0): the RM leaves
    # a ~0.02 residual, and a2 is the eff-kappa at which <B>=meanB, so meanB is the physically correct b.
    a[:, 0] = a[:, 5]
    return a

fig, axes = plt.subplots(1, len(betas), figsize=(6.0 * len(betas), 5.0), squeeze=False)
report = []
for ax, beta in zip(axes[0], betas):
    # canonical curves
    branch_b = {}
    for start, col in (('hot', 'C0'), ('cold', 'C3')):
        pts = canon.get((beta, start))
        if not pts: continue
        kap = np.array([p[0] for p in pts]); bb = np.array([p[1] for p in pts]); pl = np.array([p[3] for p in pts])
        branch_b[start] = (kap, bb, pl)
        ax.plot(bb, kap, 'o-', color=col, ms=4, lw=1, label=f'canonical {start} (b vs $\\kappa$)')
    # single-phase mask: where hot & cold <L_link> agree (no gauge hysteresis)
    smooth_k = []
    if 'hot' in branch_b and 'cold' in branch_b:
        kh, bh, _ = branch_b['hot']; kc, bc, _ = branch_b['cold']
        common = sorted(set(np.round(kh, 3)) & set(np.round(kc, 3)))
        for kk in common:
            bhi = bh[np.argmin(np.abs(kh - kk))]; bci = bc[np.argmin(np.abs(kc - kk))]
            if abs(bhi - bci) < 0.01: smooth_k.append(kk)
    # LLR points
    llr = load_llr(beta)
    devs = []
    if llr is not None:
        for side, mk in ((0, 'D'), (1, 's')):
            L = llr[llr[:, 8] == side]
            if not len(L): continue
            ax.plot(L[:, 0], L[:, 2], mk, color='k', ms=6, mfc='none',
                    label='LLR a2(b)' if side == 0 else None)
        # validation: for each canonical SMOOTH kappa, invert -> b, read LLR a2 at that b, compare to kappa
        for start in ('hot', 'cold'):
            if start not in branch_b: continue
            kap, bb, _ = branch_b[start]
            for kk, bcan in zip(kap, bb):
                if smooth_k and round(kk, 3) not in [round(x, 3) for x in smooth_k]: continue
                # LLR a2 interpolated at b=bcan (use whichever side covers it)
                allL = llr[np.argsort(llr[:, 0])]
                if bcan < allL[:, 0].min() or bcan > allL[:, 0].max(): continue
                a2_at = np.interp(bcan, allL[:, 0], allL[:, 2])
                devs.append((kk, bcan, a2_at, a2_at - kk))
    ax.set_xlabel('b = $\\langle$L$_{link}\\rangle$'); ax.set_ylabel('$\\kappa$  (canonical)  /  a2(b)  (LLR)')
    ax.set_title(f'$\\beta$ = {beta}'); ax.legend(fontsize=8); ax.grid(alpha=0.3)
    if devs:
        d = np.array([x[3] for x in devs])
        maxdev = np.max(np.abs(d)); meandev = np.mean(np.abs(d))
        verdict = 'PASS' if maxdev < 0.30 else 'FAIL'
        report.append((beta, len(devs), meandev, maxdev, verdict))
        ax.text(0.05, 0.95, f'{verdict}\nmax|a2-$\\kappa$|={maxdev:.2f}\nmean={meandev:.2f}',
                transform=ax.transAxes, va='top', fontsize=9,
                bbox=dict(fc='lightgreen' if verdict == 'PASS' else 'salmon', alpha=0.6))
    else:
        report.append((beta, 0, None, None, 'NO-DATA'))

fig.suptitle('P2: 1D-B LLR a2(b) vs CANONICAL $\\kappa$(b) -- does matter_local_B reconstruct the true coupling?',
             fontsize=11)
fig.tight_layout(rect=[0, 0, 1, 0.95]); fig.savefig(out, dpi=120)
print(f'wrote {out}')
print(f'\n{"beta":>6} {"n_pts":>6} {"mean|dev|":>10} {"max|dev|":>10}  verdict')
for beta, n, md, mx, v in report:
    print(f'{beta:>6} {n:>6} {("%.3f"%md) if md is not None else "--":>10} {("%.3f"%mx) if mx is not None else "--":>10}  {v}')
print('\nVALIDATION: a2(b) must lie on the canonical kappa(b) in single-phase regions (max|a2-kappa|<0.30).')
print('U(1) FAILED this (6x swing). PASS => matter_local_B reconstructs the true coupling => 2D B-window is sound.')
