#!/usr/bin/env python3
"""SU(2)->2T first-order freezing line beta_f(kappa) from the LLR Maxwell construction, overlaid on the
hot/cold hysteresis coexistence band and the pure-2T endpoint. This is the PRECISE first-order line that
HMC cannot tunnel -- the deliverable of the LLR campaign. Consumes the heatbath MULTISEED files
(su2_bt_B/llrms_L8_k<k>_s<s>.out; legacy single-seed su2_bt_B/llr_L8_k<k>.out also picked up): per seed we
average beta_f over the resid-filter (resid_max in 0.06-0.10), then report mean +/- the full spread across
all seed x filter values (captures BOTH seed scatter and filter sensitivity). Points with a large spread
(sparse usable cells / few seeds, e.g. deep kappa) are drawn open."""
import glob, re, os, numpy as np
from collections import defaultdict
import importlib.util as u
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

spec = u.spec_from_file_location('bf', os.path.join(os.path.dirname(__file__), 'su2_llr_betaf.py'))
bf = u.module_from_spec(spec); spec.loader.exec_module(bf)

# --- LLR beta_f(kappa): group every seed file by kappa, fold in filter sensitivity ---
# A Maxwell beta_f is only physical if the surviving cells sample BOTH branches (an ordered cell with
# meanE<0.25 AND a disordered one with meanE>0.35); otherwise the construction is BRANCH-PINNED -- the
# resid filter kept one branch only and beta_f collapses to that branch's slope (NOT a transition).
two_br = defaultdict(list)                             # k -> beta_f from genuine two-branch crossings
pinned = defaultdict(list)                             # k -> beta_f from single-branch (unreliable) fits
nseed  = defaultdict(set)                              # k -> seeds that yielded >=1 two-branch value
# Multiseed heatbath files ONLY (validated momentum-fix + two-phase-RM run); do NOT mix in the earlier
# single-seed llr_L8_*/llr2_L8_* generations -- different params/pre-fix would corrupt the line.
for pat in ('su2_bt_B/llrms_L8_k*_s*.out',):
    for f in sorted(glob.glob(pat)):
        m = re.search(r'_k(\d+)_s(\d+)\.out', f)
        if not m: continue
        k = int(m.group(1)); sd = m.group(2)
        for rm in (0.06, 0.08, 0.10):
            e, A, a1, mE = bf.load(f, resid_max=rm)
            if len(A) < 4: continue
            v = bf.beta_f(A, a1)[0]
            if not v: continue
            if (mE < 0.25).any() and (mE > 0.35).any():
                two_br[k].append(v); nseed[k].add(sd)
            else:
                pinned[k].append(v)
pts = []                                               # (k, beta_f, half_spread, n_seed, reliable)
for k in sorted(set(two_br) | set(pinned)):
    if two_br[k]:                                      # genuine crossing(s) -> reliable
        v = np.array(two_br[k]); pts.append((k, float(v.mean()), float((v.max()-v.min())/2), len(nseed[k]), True))
    else:                                              # only branch-pinned fits -> report but flag
        v = np.array(pinned[k]); pts.append((k, float(v.mean()), float((v.max()-v.min())/2), 0, False))
pts.sort()

fig, ax = plt.subplots(figsize=(8.5, 6))
# hysteresis coexistence band (from the hot/cold scan: where plaq_cold-plaq_hot>0.05), per kappa
HYST = {4: (2.2, 2.6), 5: (2.2, 2.6), 6: (2.2, 2.4), 8: (2.2, 2.6)}   # measured loops (B_L8_* vs B_L8cold_*)
hk = sorted(HYST); ax.fill_betweenx(hk, [HYST[k][0] for k in hk], [HYST[k][1] for k in hk],
            alpha=0.15, color='darkred', zorder=0, label='hysteresis coexistence band (HMC, L=8)')

# pure-2T endpoint
ax.axvline(2.24, ls=':', color='gray', alpha=0.8); ax.text(2.24, 8.4, 'pure-2T\n2.24', fontsize=8, ha='center', color='gray')

# LLR points: solid = genuine two-branch Maxwell crossing; open square = branch-pinned (single branch
# survived the resid filter -> NOT a real transition beta_f, needs stiffer restraint / re-centered window)
for k, b, err, n, reliable in pts:
    ax.errorbar([b], [k], xerr=[err], fmt='o' if reliable else 's', ms=9, color='darkred',
                mfc='darkred' if reliable else 'white', mec='darkred', lw=1.5, capsize=4, zorder=5)
    ax.annotate(f'{b:.2f}{"" if reliable else " (pinned)"}', (b, k), textcoords='offset points',
                xytext=(8, 6), fontsize=8, color='darkred')
# connect only the reliable (two-branch) points
stab = [(b, k) for k, b, err, n, reliable in pts if reliable]
if len(stab) >= 2:
    o = sorted(stab, key=lambda p: p[1]); ax.plot([p[0] for p in o], [p[1] for p in o], '-', color='darkred', lw=2, zorder=4,
              label='LLR beta_f(kappa) first-order line (Maxwell, L=8)')
ax.plot([], [], 's', mfc='white', mec='darkred', label='branch-pinned (no coexistence sampled; needs stiffer restraint)')

ax.set_xlabel('beta_f (gauge)'); ax.set_ylabel('kappa (Higgs hopping)')
ax.set_ylim(3, 9); ax.set_xlim(1.6, 3.0)
ax.set_title('SU(2)->2T (BT): precise first-order freezing line beta_f(kappa) via LLR\n'
             '(density-of-states Maxwell construction; HMC cannot tunnel this line)')
ax.legend(fontsize=8, loc='lower right'); ax.grid(alpha=0.3)
plt.tight_layout(); plt.savefig('su2_llr_line.png', dpi=130); print('wrote su2_llr_line.png')
print('LLR beta_f(kappa): ' + ', '.join(
    f'k{k}:{b:.3f}+/-{e:.3f}{"" if reliable else "(PINNED)"}' for k, b, e, n, reliable in pts))
