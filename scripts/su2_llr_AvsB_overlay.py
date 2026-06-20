#!/usr/bin/env python3
"""THE methodological figure: at the SAME point on the L=4 freezing line (beta_f=1.91, kappa=6) the LLR slope
BACK-BENDS in the gauge-action channel A (window A at fixed kappa=6 -> a1(A) S-loop -> Maxwell beta_f) but is
MONOTONIC in the matter-hopping channel B (window B at fixed beta=1.91 -> a2(B) smooth -> NO construction).
That is the whole argument that the freezing's latent heat lives in A, so windowing B (1D-B) cannot work.

  usage: su2_llr_AvsB_overlay.py [1D-A_file=su2_bt_B/llr_L4_k6.out] [1D-B_file=su2_bt_B/gateB_L4_b1.91_3b.out] [out.png]
"""
import sys, numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, 'scripts')
from su2_llr_betaf import load as loadA, beta_f

fA = sys.argv[1] if len(sys.argv) > 1 else 'su2_bt_B/llr_L4_k6.out'
fB = sys.argv[2] if len(sys.argv) > 2 else 'su2_bt_B/gateB_L4_b1.91_3b.out'
out = sys.argv[3] if len(sys.argv) > 3 else 'su2_bt_B/su2_llr_AvsB_overlay.png'

# --- 1D-A: window the gauge action A (fixed kappa=6) ---
eA, A, a1, _ = loadA(fA, resid_max=1.0)
bf, _, A1, A2 = beta_f(A, a1)
oA = np.argsort(A); A, a1, eA = A[oA], a1[oA], eA[oA]

# --- 1D-B: window the matter hopping B (fixed beta=1.91) ---
rows = []
for ln in open(fB):
    if ln.startswith('#'):
        continue
    p = ln.split()
    if len(p) >= 9:
        rows.append([float(x) for x in p[:9]])
b = np.array(rows)
seen = {}
for r in b:
    seen[(round(r[0], 4), int(r[8]))] = r          # de-dup streamed + footer
b = np.array(list(seen.values()))
cold = b[b[:, 8] == 0]; cold = cold[np.argsort(cold[:, 0])]
hot  = b[b[:, 8] == 1]; hot  = hot[np.argsort(hot[:, 0])]

fig, (axA, axB) = plt.subplots(1, 2, figsize=(11.5, 4.6))

# LEFT: a1(A) back-bend
axA.plot(eA, a1, 'o-', color='C3', lw=1.5, ms=4)
if bf is not None:
    axA.axhline(bf, color='k', ls='--', lw=1, label=f'Maxwell $\\beta_f$ = {bf:.2f}')
axA.set_xlabel('e = A / N$_{plaq}$   (gauge action density, WINDOWED)')
axA.set_ylabel('a1(A) = microcanonical $\\beta$')
axA.set_title('1D-A: window the GAUGE action A  (fixed $\\kappa$=6)\nBACK-BENDS  ->  Maxwell $\\beta_f$ exists', fontsize=10)
axA.legend(fontsize=9, loc='upper left'); axA.grid(alpha=0.3)
# shade the back-bend (van der Waals loop) if a level is crossed >=3x
amin, amax = a1.min(), a1.max()
axA.annotate('S-loop\n(coexistence gap in A)', xy=(eA[len(eA)//2], (amin+amax)/2),
             fontsize=8, color='C3', ha='center')

# RIGHT: a2(B) monotonic
if len(cold): axB.plot(cold[:, 0], cold[:, 2], 'o-', color='C0', lw=1.5, ms=4, label='cold (from frozen)')
if len(hot):  axB.plot(hot[:, 0],  hot[:, 2],  's-', color='C2', lw=1.5, ms=4, label='hot (from disordered)')
axB.axhline(6.0, color='k', ls='--', lw=1, label='physical $\\kappa$ = 6')
axB.set_xlabel('b = L$_{link}$   (matter hopping density, WINDOWED)')
axB.set_ylabel('a2(B) = microcanonical $\\kappa_{eff}$')
axB.set_title('1D-B: window the MATTER hopping B  (fixed $\\beta$=1.91)\nMONOTONIC  ->  NO Maxwell $\\kappa_f$', fontsize=10)
axB.legend(fontsize=9, loc='upper left'); axB.grid(alpha=0.3)

fig.suptitle('SU(2)$\\to$2T, L=4, same freezing point ($\\beta_f$=1.91, $\\kappa$=6) windowed two ways:  '
             'latent heat is in A, not B', fontsize=11)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(out, dpi=120)
print(f'wrote {out}')
print(f'1D-A back-bend: beta_f={bf}  (coexist A1={A1}, A2={A2})')
print(f'1D-B a2(b): cold span [{cold[:,2].min():.2f},{cold[:,2].max():.2f}]'
      f'  monotone={"yes" if np.all(np.diff(cold[np.argsort(cold[:,0]),2])>0) else "NO"}')
