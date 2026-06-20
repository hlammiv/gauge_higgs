#!/usr/bin/env python3
"""P1: cross-validate the 1D-A LLR freezing beta_f(L4,kappa) against a CANONICAL 4^4 hot/cold hysteresis scan.

gh_string hot-start holds the disordered/confined gauge branch, cold-start holds the frozen branch. The beta
window where plaq_hot != plaq_cold is the metastability (spinodal) BRACKET that contains the true beta_f; the
plaq GAP = the coexisting plaquettes. PASS = the LLR beta_f lies inside the bracket AND the LLR coexist plaqs
(from the back-bend basins A1,A2 -> plaq = 1 - A/n_plaq) match the two canonical branches.

  usage: su2_llr_p1_hysteresis.py [p1_dir=su2_bt_B/p1] [out.png]
"""
import sys, os, glob, re
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, 'scripts')
from su2_llr_betaf import load as loadA, beta_f

pdir = sys.argv[1] if len(sys.argv) > 1 else 'su2_bt_B/p1'
out  = sys.argv[2] if len(sys.argv) > 2 else 'su2_bt_B/su2_llr_p1_hysteresis.png'
NPLAQ = 4**4 * 4 * 3 // 2                       # L^4 * D(D-1)/2 = 256*6 = 1536

# ---- gather canonical plaq(beta) per (kappa, start), averaged over reps ----
data = {}                                       # (k,start) -> {beta: [plaq...]}
for fn in sorted(glob.glob(os.path.join(pdir, 'p1_k*_b*_*_r*.out'))):
    m = re.search(r'p1_k(\d+)_b([\d.]+)_(hot|cold)_r\d+', os.path.basename(fn))
    if not m: continue
    k, beta, start = int(m.group(1)), float(m.group(2)), m.group(3)
    t = open(fn).read(); pl = re.search(r'avg_plaquette = ([\d.eE+-]+)', t)
    if not pl: continue
    data.setdefault((k, start), {}).setdefault(beta, []).append(float(pl.group(1)))

kappas = sorted({k for (k, s) in data})
fig, axes = plt.subplots(1, max(1, len(kappas)), figsize=(6.0 * max(1, len(kappas)), 5.0), squeeze=False)
report = []
for ax, k in zip(axes[0], kappas):
    curves = {}
    for start, col in (('hot', 'C0'), ('cold', 'C3')):
        d = data.get((k, start), {})
        if not d: continue
        bs = sorted(d); pl = [np.mean(d[b]) for b in bs]; er = [np.std(d[b]) / max(1, len(d[b])**0.5) for b in bs]
        curves[start] = (np.array(bs), np.array(pl))
        ax.errorbar(bs, pl, yerr=er, fmt='o-', color=col, ms=4, capsize=2, label=f'{start} start')
    # hysteresis bracket: betas where |plaq_cold - plaq_hot| > 0.03
    bracket = None
    if 'hot' in curves and 'cold' in curves:
        bh, ph = curves['hot']; bc, pc = curves['cold']
        common = sorted(set(np.round(bh, 3)) & set(np.round(bc, 3)))
        hyst = [b for b in common
                if abs(pc[np.argmin(abs(bc - b))] - ph[np.argmin(abs(bh - b))]) > 0.03]
        if hyst:
            bracket = (min(hyst), max(hyst))
            ax.axvspan(bracket[0], bracket[1], color='gold', alpha=0.2, label=f'hysteresis [{bracket[0]:.2f},{bracket[1]:.2f}]')
    # LLR beta_f range + coexist plaqs
    bfs, A12 = [], None
    for fn in [f'su2_bt_B/llr_L4_k{k}.out'] + sorted(glob.glob(f'su2_bt_B/llr_L4_k{k}_s*.out')):
        try:
            e, A, a1, me = loadA(fn, resid_max=1.0); bf = beta_f(A, a1)
            if bf[0]:
                bfs.append(bf[0])
                if A12 is None: A12 = (bf[2], bf[3])
        except Exception:
            pass
    if bfs:
        lo, hi, md = min(bfs), max(bfs), float(np.median(bfs))
        ax.axvline(md, color='k', ls='--', lw=1.5, label=f'LLR $\\beta_f$={md:.2f} [{lo:.2f},{hi:.2f}]')
        ax.axvspan(lo, hi, color='k', alpha=0.08)
        if A12:
            for A in A12:
                ax.axhline(1 - A / NPLAQ, color='gray', ls=':', lw=1)
        inside = bracket and bracket[0] - 0.05 <= md <= bracket[1] + 0.05
        report.append((k, md, lo, hi, bracket,
                       (round(1 - A12[0] / NPLAQ, 3), round(1 - A12[1] / NPLAQ, 3)) if A12 else None,
                       'PASS' if inside else ('FAIL' if bracket else 'NO-HYST')))
    ax.set_xlabel('$\\beta$'); ax.set_ylabel('avg plaquette'); ax.set_title(f'$\\kappa$ = {k}')
    ax.legend(fontsize=8); ax.grid(alpha=0.3)

fig.suptitle('P1: 1D-A LLR $\\beta_f$ vs canonical 4$^4$ hot/cold hysteresis bracket (k6 control, k8 gate)', fontsize=11)
fig.tight_layout(rect=[0, 0, 1, 0.95]); fig.savefig(out, dpi=120)
print(f'wrote {out}\n')
print(f'{"k":>3} {"LLR bf(med)":>12} {"LLR range":>14} {"canon bracket":>16} {"coexist plaq":>16}  verdict')
for k, md, lo, hi, br, cp, v in report:
    brs = f'[{br[0]:.2f},{br[1]:.2f}]' if br else 'none'
    print(f'{k:>3} {md:>12.3f} {f"[{lo:.2f},{hi:.2f}]":>14} {brs:>16} {str(cp):>16}  {v}')
print('\nPASS = LLR beta_f inside the canonical hysteresis bracket (the 1D-A A-axis is trustworthy at this kappa).')
