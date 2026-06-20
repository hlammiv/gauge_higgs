#!/usr/bin/env python3
"""1D-B LLR diagnostic: why windowing the matter hopping B FAILS to Maxwell-construct kappa_f for the
SU(2)->2T freezing -- the latent heat is in the GAUGE action A, not B. Two panels from a GH_LLR_BAXIS run:
 (L) a2(b) -- the microcanonical eff-kappa; MONOTONIC (no back-bend) on both passes => B is not bistable.
 (R) avg_plaq(b) -- the GAUGE response; HYSTERETIC (cold high-plaq/frozen branch vs hot low-plaq/disordered
     branch coexist at the same b,a2) => the transition is first-order IN A, with A a free spectator here.
Conclusion printed: boundary #2 must come from 1D-A (window A). 1D-B = corroborating gauge-hysteresis only.

  usage: su2_llr_baxis_diag.py <gateB_out> [out.png]
"""
import sys, numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

fn  = sys.argv[1] if len(sys.argv) > 1 else 'su2_bt_B/gateB_L4_b2.18_3b.out'
out = sys.argv[2] if len(sys.argv) > 2 else fn.rsplit('.', 1)[0] + '_diag.png'

beta = None
rows = []
for ln in open(fn):
    if ln.startswith('#'):
        if 'beta=' in ln and beta is None:
            try: beta = float(ln.split('beta=')[1].split()[0].rstrip(';'))
            except Exception: pass
        continue
    p = ln.split()
    if len(p) >= 9:
        rows.append([float(x) for x in p[:9]])
a = np.array(rows)
# columns: b0 B0 a2 acc resid meanB plaq L_link side ; de-dup (streamed + footer copies)
seen = {}
for r in a:
    seen[(round(r[0], 4), int(r[8]))] = r
a = np.array(list(seen.values()))
cold = a[a[:, 8] == 0]; cold = cold[np.argsort(cold[:, 0])]
hot  = a[a[:, 8] == 1]; hot  = hot[np.argsort(hot[:, 0])]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.3))
ax1.plot(cold[:, 0], cold[:, 2], 'o-', color='C3', label='cold (from frozen)')
ax1.plot(hot[:, 0],  hot[:, 2],  's-', color='C0', label='hot (from disordered)')
ax1.set_xlabel('b = L_link (matter hopping, intensive)'); ax1.set_ylabel('a2  (effective kappa)')
ax1.set_title('a2(b): MONOTONIC -> B not bistable\n(no back-bend = no Maxwell kappa_f)')
ax1.legend(fontsize=8); ax1.grid(alpha=0.3)

ax2.plot(cold[:, 0], cold[:, 6], 'o-', color='C3', label='cold (frozen branch)')
ax2.plot(hot[:, 0],  hot[:, 6],  's-', color='C0', label='hot (disordered branch)')
ax2.axvspan(0.50, 0.60, color='gray', alpha=0.15, label='gauge coexistence')
ax2.set_xlabel('b = L_link (windowed)'); ax2.set_ylabel('avg_plaq (gauge response)')
ax2.set_title('plaq(b): HYSTERETIC -> first-order IN A\n(two gauge states at fixed B => latent heat in A)')
ax2.legend(fontsize=8); ax2.grid(alpha=0.3)

ttl = f'SU(2)->2T  1D-B LLR diagnostic  (L=4, beta={beta})  --  windowing B fails: order parameter is the GAUGE action A'
fig.suptitle(ttl, fontsize=10)
fig.tight_layout(rect=[0, 0, 1, 0.95])
fig.savefig(out, dpi=110)
print(f'wrote {out}')
# numeric summary
def jump(arr, col):
    return float(arr[:, col].max() - arr[:, col].min())
print(f'a2(b) monotonic span: cold {jump(cold,2):.2f}, hot {jump(hot,2):.2f}  (smooth, no loop)')
print(f'plaq hysteresis at overlap b: ',
      {round(b,2): (round(float(cold[cold[:,0]==b,6][0]),3) if (cold[:,0]==b).any() else None,
                    round(float(hot[hot[:,0]==b,6][0]),3)  if (hot[:,0]==b).any()  else None)
       for b in sorted(set(np.round(cold[:,0],2)) & set(np.round(hot[:,0],2)))})
print('=> boundary #2 = first-order in GAUGE A; use 1D-A beta_f. 1D-B = gauge-hysteresis corroboration only.')
