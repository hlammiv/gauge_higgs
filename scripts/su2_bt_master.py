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

def llr_betaf_L(L):
    """Validated LLR equal-weight beta_f at volume L (su2_bt_B/llr_L{L}_k*.out; hard-window + interp seed).
    Returns {kappa: (beta_f, latent_e, clean)}. clean = a FULL ordered<->disordered gap (latent>0.10)."""
    out = {}
    for f in glob.glob(f"{DATADIR}/llr_L{L}_k*.out"):
        m = re.search(rf"llr_L{L}_k(\d+)\.out$", f)
        if not m: continue
        e, A, a1, mE = _betaf.load(f)
        if len(A) < 4: e, A, a1, mE = _betaf.load(f, resid_max=0.10)
        if len(A) < 4: continue
        b, _lnrho, A1, A2 = _betaf.beta_f(A, a1)
        if b is None: continue
        latent = (A2 - A1) / (6 * L**4) if (A1 and A2) else float("nan")
        out[int(m.group(1))] = (b, latent, latent > 0.10)
    return out

def llr_betaf_L4(): return llr_betaf_L(4)

def llr_fss():
    """LLR finite-size scaling of the FREEZING line (boundary #2): beta_f(L=4) + beta_f(L=6) extrapolated
    to beta_f(inf) via beta_f(L) = binf - c/L^4 (2-point). Returns {kappa: (b4, b6, binf)}. The equal-weight
    LLR is the proper locator (HMC cannot tunnel the 1st-order line; the chi_plaq spike is grid-edge-pinned
    and start-dependent). 2-point FSS is PRELIMINARY -- the L=8 rung firms it; k8's thin back-bend (small
    latent) makes its extrapolation the least certain."""
    b4 = llr_betaf_L(4); b6 = llr_betaf_L(6); out = {}
    for k in set(b4) & set(b6):
        x4, x6 = b4[k][0], b6[k][0]
        out[k] = (x4, x6, x6 + (x6 - x4) / ((6.0 / 4.0) ** 4 - 1))   # binf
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

# ===================== PLOT: 3 GAUGE PHASES (U(1) q-master style) =====================
# THREE gauge-field phases, TWO boundaries:
#   #1 BULK CROSSOVER beta_X(kappa) ~ 2.15 (tracked chi_plaq specific-heat peak in [1.6,2.4], roughly
#      kappa-INDEPENDENT = the SU(2) strong->weak-coupling crossover from kappa=0 up): CONFINED <-> WEAK-COUPLING.
#   #2 FREEZING line beta_f(kappa) (1st-order, kappa>=kappa*; chi_plaq spike 132/47/21 at k4/6/8 -> pure-2T
#      2.24): WEAK-COUPLING <-> HIGGS/FROZEN-2T (link locks to 2T). Terminates at the critical endpoint kappa*.
# The weak-coupling phase is the wedge BETWEEN them (open to beta->inf for kappa<kappa*, capped by freezing above).
llr4 = llr_betaf_L4()                                   # validated equal-weight beta_f(L=4) DATA
KSTAR = 3.5                                             # freezing endpoint / triple (order map: (3,4])
KLO, KHI = 0.2, 10.0; XLO, XHI = 1.4, 2.9

# ---- boundary #1 DATA: the sigma_fund KNEE -- the ORDER PARAMETER (gh_string Creutz string tension),
#      cleaner than the chi_plaq argmax. The bulk crossover = beta where sigma_fund crosses ~0.30 (half the
#      confined ~0.5) on the way down. Cold-start files override hot (equilibrium frozen branch at high k). ----
def _load_sigma_L8():
    import glob as _g
    d = {}
    for f in sorted(_g.glob('su2_bt_B/ghs_L8_b*_k*.out')) + sorted(_g.glob('su2_bt_B/ghs_L8cold_b*_k*.out')):
        m = re.search(r'_b([0-9.]+)_k([0-9.]+)\.out$', f)
        if not m: continue
        b, kk = float(m.group(1)), float(m.group(2)); t = open(f).read()
        ms = re.search(r'sigma_fund = ([0-9.]+)', t)
        if not ms: continue
        cold = 'cold' in f
        if (b, kk) not in d or cold: d[(b, kk)] = (float(ms.group(1)), cold)
    return d
SIG = _load_sigma_L8()
bX_data = []
for k in sorted({kk for (b, kk) in SIG}):
    pts = sorted((b, SIG[(b, kk)][0]) for (b, kk) in SIG if kk == k)
    bs = [b for b, s in pts]; ss = [s for b, s in pts]
    for i in range(len(bs) - 1):
        if ss[i] >= 0.30 > ss[i + 1]:
            bX_data.append((k, bs[i] + (0.30 - ss[i]) / (ss[i + 1] - ss[i]) * (bs[i + 1] - bs[i]))); break
bX_data.sort()
# ---- boundary #2 DATA: 1st-order freezing -- chi_plaq spike location (gauge is_trans) + validated LLR-L4 ----
# ---- boundary #2 DATA: the LLR equal-weight freezing line, FSS-extrapolated (L4+L6 -> beta_f(inf)).
#      This REPLACES the chi_plaq 1st-order spike (grid-edge-pinned at 2.6 + start-dependent = artifact). ----
FSS = llr_fss()                                                     # {kappa: (b4, b6, binf)}
bF_inf = sorted((k, v[2]) for k, v in FSS.items())                 # beta_f(inf) = the freezing boundary
bF_l4  = sorted((k, v[0]) for k, v in FSS.items())                 # L=4 rung
bF_l6  = sorted((k, v[1]) for k, v in FSS.items())                 # L=6 rung

# data-interpolated boundaries (for region shading)
kg = np.logspace(np.log10(KLO), np.log10(KHI), 240)
kx = np.array([k for k, b in bX_data]); bx = np.array([b for k, b in bX_data])
bX = np.interp(kg, kx, bx)                                          # #1 from chi_plaq-peak data
kf = np.array([k for k, b in bF_inf] + [KHI]); bf = np.array([b for k, b in bF_inf] + [BETA_F_2T])
bF = np.interp(kg, kf, bf)                                          # #2 = LLR beta_f(inf) + 2.24 endpoint

fig, ax = plt.subplots(figsize=(9.4, 7))
ax.set_yscale('log'); ax.set_ylim(KLO, KHI); ax.set_xlim(XLO, XHI)

# --- 3 shaded regions (bounded by the DATA-interpolated curves) ---
hi = kg >= KSTAR
rightWC = np.where(kg >= KSTAR, bF, XHI)
ax.fill_betweenx(kg, XLO, bX, color='tab:green',  alpha=0.12, zorder=0)          # CONFINED
ax.fill_betweenx(kg, bX, rightWC, color='tab:blue', alpha=0.12, zorder=0)        # WEAK-COUPLING
ax.fill_betweenx(kg[hi], bF[hi], XHI, color='tab:purple', alpha=0.14, zorder=0)  # HIGGS/FROZEN-2T

# --- #1 DATA points (chi_plaq peak) + guide ---
ax.plot([b for k, b in bX_data], [k for k, b in bX_data], 'o', ms=7, color='darkgreen', zorder=5,
        label=r'#1 bulk crossover -- DATA: $\sigma_{fund}$ knee (L=8, order parameter)')
ax.plot(bX, kg, '--', color='darkgreen', lw=1.4, alpha=0.7, zorder=4)            # guide through #1 data
# --- #2 DATA points: chi_plaq 1st-order spike (L=8) + LLR-L4 ---
# LLR FSS rungs (small, faint) + the extrapolated freezing boundary (large filled)
ax.plot([b for k, b in bF_l4], [k for k, b in bF_l4], '.', ms=6, color='salmon', alpha=0.7, zorder=4, label=r'LLR $\beta_f$(L=4)')
ax.plot([b for k, b in bF_l6], [k for k, b in bF_l6], 'x', ms=6, color='indianred', alpha=0.8, zorder=4, label=r'LLR $\beta_f$(L=6)')
ax.plot([b for k, b in bF_inf], [k for k, b in bF_inf], 'D', ms=9, color='darkred', zorder=5,
        label=r'#2 freezing -- DATA: LLR $\beta_f(\infty)$ (L4+L6 FSS, equal-weight)')
ax.plot(bF[hi], kg[hi], '-', color='darkred', lw=1.6, alpha=0.7, zorder=4)       # guide through beta_f(inf) -> 2.24
ax.plot([BETA_F_2T], [KHI], 'v', ms=10, color='red', zorder=6, label=r'pure-2T $\beta_f{=}2.24$ ($\kappa{\to}\infty$)')
ax.axvline(BETA_F_2T, ls=':', color='red', alpha=0.4, zorder=2)

# --- phase labels ---
ax.text(1.62, 0.9, 'CONFINED', fontsize=14, color='darkgreen', ha='center', weight='bold')
ax.text(2.62, 0.55, 'WEAK-\nCOUPLING', fontsize=12, color='tab:blue', ha='center', va='center', weight='bold')
ax.text(2.70, 6.5, 'HIGGS /\nFROZEN-2T', fontsize=12, color='tab:purple', ha='center', va='center', weight='bold')

ax.set_xlabel(r'$\beta$ (gauge)'); ax.set_ylabel(r'$\kappa$ (Higgs hopping, log)')
ax.set_title(r'SU(2)$\to$2T (BT) frozen-Higgs: THREE gauge phases (spin-3, $|\phi|{=}1$) -- DATA points + guides' + '\n' +
             r'#1 bulk crossover ($\sigma_{fund}$ knee) $|$ #2 freezing (LLR $\beta_f(\infty)$, L4+L6 FSS) $\to$ pure-2T 2.24')
ax.legend(fontsize=8, loc='upper left', framealpha=0.92); ax.grid(alpha=0.25, which='both')
plt.tight_layout(); plt.savefig('su2_bt_master.png', dpi=130); print('wrote su2_bt_master.png')

print('#1 bulk-crossover DATA (sigma_fund knee, beta): ' + ', '.join(f'k{k}:{b:.2f}' for k, b in bX_data))
print('#2 freezing LLR FSS (k: L4 L6 -> binf): ' + ', '.join(f'k{k}:{v[0]:.2f},{v[1]:.2f}->{v[2]:.2f}' for k, v in sorted(FSS.items())) + ' ; pure-2T 2.24')
print('NOTE: boundaries are MEASURED points (markers) + guide lines through them; sigma_fund L8/L12 FSS will refine.')
