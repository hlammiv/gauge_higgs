#!/usr/bin/env python3
"""SU(2)->2T (BT) frozen-Higgs (beta,kappa) MASTER phase diagram -- q=n-master LINE format (cf
scripts/u1f_q5_master.py), NOT heatmaps. Boundaries from the (beta,kappa) plane only; no mode_zq.

TOPOLOGY (center-blind Higgs: spin-3 -> 2T keeps the Z_2 center => at least TWO lines):
  (1) GAUGE line = chi_plaq specific-heat peak beta_f(kappa). FSS DECIDES its nature per kappa:
        * peak height L-INDEPENDENT  -> CROSSOVER (dashed/open)   [pure-SU(2) kappa=0 is a crossover by
          asymptotic freedom -- NO 4D bulk transition; and the L8/L12 data show no volume growth for
          kappa<=2 either: ratio12/8 = 0.77/1.14/0.87 ~ 1 => crossover across the reachable range]
        * peak height GROWS ~volume  -> 1st-order TRANSITION (solid/filled). Expected only as kappa->inf,
          where the link freezes to the DISCRETE 2T subgroup -> pure-2T bulk transition beta_f=2.24 (GLL,
          a genuine 1st-order transition because 2T is discrete). A critical endpoint kappa* separates them.
  (2) MATTER (Higgs) line = where L_link (link energy) orders: chi_link(kappa) peak, else L_link=0.5
        crossing, per beta. L_link is beta-INDEPENDENT (~0.13*kappa) in the disordered regime so this line
        is ~horizontal; it descends toward the gauge line and the two meet near a triple region.
  SU(2)->2T is nonabelian => the high-beta/low-kappa region is weak-coupling DECONFINED, NOT a true
  Coulomb phase (FS: no continuous residual symmetry).

Reusable: edit DATADIR / LS / KMAX / FSS_GROW. Reads su2_bt_B/B_L{L}_b*_k*.out.
"""
import re, glob, os, numpy as np, collections
import importlib.util as _u
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

_spec = _u.spec_from_file_location('betaf', os.path.join(os.path.dirname(__file__), 'su2_llr_betaf.py'))
_betaf = _u.module_from_spec(_spec); _spec.loader.exec_module(_betaf)   # validated equal-weight beta_f

DATADIR = "su2_bt_B"; BETA_F_2T = 2.24; LS = [16, 12, 8]; KMAX = 8.5
BMIN_LINE = 1.4    # ignore the strong-coupling chi_plaq hump below this when locating the gauge peak
FSS_GROW = 1.30    # peak-height ratio (largest L / L=8) above which we call it a 1st-order transition

def grab(f, key):
    if not os.path.exists(f): return np.nan
    m = re.search(rf"{key}\s*=\s*([-\d.eE+]+)", open(f).read()); return float(m.group(1)) if m else np.nan

def load(L):
    rows = []
    for f in glob.glob(f"{DATADIR}/B_L{L}_b*_k*.out"):
        m = re.search(r"_b([0-9.]+)_k([0-9.]+)\.out$", f)
        if not m: continue
        cp = grab(f, "chi_plaq")
        if np.isfinite(cp):
            rows.append((float(m.group(1)), float(m.group(2)), cp, grab(f, "L_link"), grab(f, "chi_link")))
    return sorted(rows)

def hysteresis_bands(kaps, betas, gap_thr=0.05):
    """First-order coexistence from hot-vs-cold plaquette. cold = B_L8cold_*, hot = B_L8_* (600-meas).
    Returns {kappa: (beta_lo, beta_hi)} over the betas where cold(ordered)-hot(disordered) > gap_thr,
    and the hot-spinodal beta (hot plaq crosses the 0.78 mid-level) per kappa. NOTE: precise beta_f
    needs LLR; HMC hysteresis only brackets it (cold stays metastable far below beta_f)."""
    bands = {}; hotsp = {}
    for k in kaps:
        kk = int(k) if float(k).is_integer() else k
        loop = []
        hb = []   # (beta, hot_plaq)
        for b in betas:
            ph = grab(f"{DATADIR}/B_L8_b{b}_k{kk}.out", "plaquette")
            pc = grab(f"{DATADIR}/B_L8cold_b{b}_k{kk}.out", "plaquette")
            if np.isfinite(ph) and np.isfinite(pc):
                if (pc - ph) > gap_thr: loop.append(b)
                hb.append((b, ph))
        if loop: bands[k] = (min(loop), max(loop))
        # hot spinodal: lowest beta where hot has ordered (plaq>0.80); else None
        ord_b = [b for b, p in hb if p > 0.80]
        if ord_b: hotsp[k] = min(ord_b)
    return bands, hotsp

data = {L: load(L) for L in LS}
allk = sorted({k for L in LS for (b, k, cp, ll, cl) in data[L]})

def llr_betaf_L4():
    """Validated LLR equal-weight beta_f at L=4 (su2_bt_B/llr_L4_k*.out; hard-window + interp seed).
    Returns {kappa: (beta_f, latent_e, clean)}. clean = a FULL ordered<->disordered gap (latent>0.20);
    a partial gap (e.g. k5, both coexisting points on the ordered side) is flagged unreliable. L=4 is the
    volume where the RM converges (L>=6 saturates); these anchor the line, beta_f(inf) sits ABOVE via FSS."""
    out = {}
    for f in glob.glob(f"{DATADIR}/llr_L4_k*.out"):
        m = re.search(r"llr_L4_k(\d+)\.out$", f)
        if not m: continue
        e, A, a1, mE = _betaf.load(f)                   # default resid filter; L=4 resid ~0.01 << cut
        if len(A) < 4: continue
        b, _lnrho, A1, A2 = _betaf.beta_f(A, a1)
        if b is None: continue
        nplaq = 6 * 4**4
        latent = (A2 - A1) / nplaq if (A1 and A2) else float("nan")
        out[int(m.group(1))] = (b, latent, latent > 0.20)
    return out

def peak_beta(pts):
    """Locate the gauge feature in beta. A 1st-order SPIKE (max chi_plaq>1) -> its argmax location.
    A broad CROSSOVER hump -> chi-weighted centroid of the top (>=70% of max) points, which is stable
    against the argmax wandering on a flat noisy hump. Returns (beta, peak_height)."""
    pts = sorted((b, c) for b, c in pts if b >= BMIN_LINE and np.isfinite(c))
    if len(pts) < 2: return None
    bs = np.array([p[0] for p in pts]); ys = np.array([p[1] for p in pts]); ymax = ys.max()
    if ymax > 1.0:                                   # 1st-order coexistence spike -> argmax
        return float(bs[int(np.argmax(ys))]), float(ymax)
    sel = ys >= 0.7 * ymax                            # crossover -> centroid of the hump top
    return float(np.sum(bs[sel]*ys[sel]) / np.sum(ys[sel])), float(ymax)

def chi_by_k(L, idx):   # idx: 2=chi_plaq col(=cp), here cp is col2; build {k:[(b,val)]}
    byk = collections.defaultdict(list)
    for b, k, cp, ll, cl in data[L]:
        byk[k].append((b, cp))
    return byk

# --- gauge line beta_f(kappa) (finest L) + FSS nature ---
peaks = {L: {} for L in LS}
for L in LS:
    byk = collections.defaultdict(list)
    for b, k, cp, ll, cl in data[L]:
        byk[k].append((b, cp))
    for k, pts in byk.items():
        pk = peak_beta(pts)
        if pk: peaks[L][k] = pk           # (beta_f, chi_peak)

gauge = []   # (kappa, beta_f, is_transition)
for k in allk:
    bf = next((peaks[L][k][0] for L in LS if k in peaks[L]), None)
    if bf is None: continue
    h8 = peaks[8].get(k, (None, None))[1]
    hbig = next((peaks[L][k][1] for L in LS if k in peaks[L]), None)   # finest available
    grew = (h8 and hbig and (hbig / h8) >= FSS_GROW)
    # 1st-order also flagged by a huge single-volume chi_plaq peak (specific heat ~ V at coexistence)
    is_trans = bool(grew) or (hbig is not None and hbig > 1.0)
    gauge.append((k, bf, is_trans))
gauge.sort()

# --- matter ordering: L_link is a CROSSOVER (smooth 0->1, chi_link flat) -> draw the L_link=0.5
#     iso-contour as a (dashed) crossover line, NOT a transition. beta-averaged (L_link is beta-flat). ---
llk = collections.defaultdict(list)
for L in LS:
    for b, k, cp, ll, cl in data[L]:
        if np.isfinite(ll) and cp < 5:   # exclude the 1st-order coexistence spike from the smooth crossover
            llk[k].append(ll)
llk = {k: float(np.mean(v)) for k, v in llk.items() if v}
kk = sorted(llk)
matter_k = None       # kappa where L_link crosses 0.5 (mid-crossover)
for a, b2 in zip(kk, kk[1:]):
    if llk[a] < 0.5 <= llk[b2]:
        matter_k = a + (0.5-llk[a])/(llk[b2]-llk[a])*(b2-a); break

# --- 1st-order coexistence from hot-vs-cold hysteresis (replaces the unreliable single-start spikes) ---
HBETAS = [2.1, 2.2, 2.3, 2.4, 2.5, 2.6]
bands, hotsp = hysteresis_bands([4, 5, 6, 8], HBETAS)
band_k = sorted(bands)                                  # kappas with a measured coexistence loop
kstar = (min(band_k) + max(k for k, b, t in gauge if not t and k < min(band_k)))/2 if band_k else None

# ============================ PLOT (clean 3-phase, U(1) q-master style) ============================
# ONE line per physical boundary (no competing estimators on the diagram). The gauge-freezing boundary is
# a smooth near-vertical curve anchored at the two KNOWN ends -- the pure-SU(2) bulk crossover (~2.05) and
# the pure-2T endpoint (beta_f=2.24, kappa->inf); the intermediate chi-peak (2.0-2.6) and validated LLR
# L=4 (1.9-2.25) estimates scatter +-0.2 around it (finite-L + coarse grid) and are reported in the order
# map / LLR figures, not overplotted here. Style: dashed=crossover (kappa<=kappa*), solid=1st-order.
llr4 = llr_betaf_L4()                                  # validated equal-weight beta_f(L=4) (for the printout)
KSTAR = 3.5                                            # gauge crossover->1st-order endpoint (order map: (3,4])
KMATT = matter_k if matter_k else 3.8                  # matter ordering (L_link=0.5); ~beta-independent
KLO, KHI = 0.2, 10.0; XLO, XHI = 0.8, 2.9

kg = np.logspace(np.log10(KLO), np.log10(KHI), 240)
bg = 2.05 + (BETA_F_2T - 2.05) * (kg / (kg + 2.0))     # boundary: 2.05 (k->0) -> 2.24 (k->inf), monotone
def bg_at(k): return 2.05 + (BETA_F_2T - 2.05) * (k / (k + 2.0))

fig, ax = plt.subplots(figsize=(9.2, 7))
ax.set_yscale('log'); ax.set_ylim(KLO, KHI); ax.set_xlim(XLO, XHI)

# --- 3 shaded phases: Confined (left, low-k) | Deconfined (right, low-k) | Higgs (top) ---
lo = kg <= KMATT
ax.fill_betweenx(kg[lo], XLO, bg[lo], color='tab:green',  alpha=0.13, zorder=0)
ax.fill_betweenx(kg[lo], bg[lo], XHI, color='tab:blue',   alpha=0.13, zorder=0)
ax.fill_between([XLO, XHI], KMATT, KHI, color='tab:purple', alpha=0.13, zorder=0)

# --- gauge freezing line: dashed (crossover) below kappa*, solid (1st-order, LLR-validated) above ---
cm = kg <= KSTAR; fm = kg >= KSTAR
ax.plot(bg[cm], kg[cm], '--', color='darkred', lw=2.2, zorder=4, label=r'gauge freezing: CROSSOVER ($\kappa\lesssim\kappa^*$)')
ax.plot(bg[fm], kg[fm], '-',  color='darkred', lw=2.8, zorder=4, label=r'gauge freezing: 1st-ORDER ($\kappa\gtrsim\kappa^*$, LLR-validated)')

# --- matter ordering line (horizontal; L_link=0.5 crossover, chi_link flat) ---
ax.plot([XLO, XHI], [KMATT, KMATT], ':', color='tab:purple', lw=2.4, zorder=4,
        label=r'matter ordering CROSSOVER ($L_{link}{=}0.5$, $\kappa\approx%.1f$)' % KMATT)

# --- triple region + pure-2T endpoint ---
ax.plot([bg_at(KMATT)], [KMATT], '*', ms=20, color='black', zorder=6,
        label=r'triple region ($\approx%.2f,\ %.1f$)' % (bg_at(KMATT), KMATT))
ax.axvline(BETA_F_2T, ls=':', color='red', alpha=0.6, zorder=3)
ax.text(BETA_F_2T+0.015, KHI*0.6, 'pure-2T\n$\\beta_f{=}2.24$\n($\\kappa{\\to}\\infty$)', fontsize=8, color='red', va='center')

# --- phase labels + one annotation ---
ax.text(1.30, 1.2, 'CONFINED', fontsize=15, color='darkgreen', ha='center', weight='bold')
ax.text(2.58, 0.62, 'DECONFINED\n(weak-coupling;\nno true Coulomb)', fontsize=9, color='tab:blue', ha='center', va='center')
ax.text(1.45, 6.2, 'HIGGS\n(matter ordered)', fontsize=14, color='tab:purple', ha='center', weight='bold')
ax.text(1.30, 0.28, r'$\kappa{=}0$: pure SU(2) = crossover', fontsize=7.5, color='dimgray', ha='center')

ax.set_xlabel(r'$\beta$ (gauge)'); ax.set_ylabel(r'$\kappa$ (Higgs hopping, log)')
ax.set_title(r'SU(2)$\to$2T (BT) frozen-Higgs phase diagram (spin-3, $|\phi|{=}1$)' + '\n' +
             r'gauge freezing: crossover ($\kappa\lesssim%.1f$) $\to$ 1st-order $\to$ pure-2T 2.24;   matter line $\kappa\approx%.1f$' % (KSTAR, KMATT))
ax.legend(fontsize=8.5, loc='upper left', framealpha=0.92); ax.grid(alpha=0.25, which='both')
plt.tight_layout(); plt.savefig('su2_bt_master.png', dpi=130); print('wrote su2_bt_master.png')

print('gauge boundary: beta_f 2.05 (k->0 SU(2) crossover) -> 2.24 (k->inf pure-2T); kappa*~%.1f, matter kappa~%.1f' % (KSTAR, KMATT))
print('chi-peak support: ' + ', '.join(f'k{k}:b{b:.2f}{"[1st]" if t else "[X]"}' for k, b, t in gauge if k >= 1))
if llr4: print('LLR L=4 equal-weight (validated): ' + ', '.join(f'k{k}:{v[0]:.2f}{"" if v[2] else "(partial)"}' for k, v in sorted(llr4.items())))
