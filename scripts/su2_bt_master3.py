#!/usr/bin/env python3
"""bt_master v3 -- the PROVEN-tools phase diagram (per docs/su2_bt_weakhiggs_observable_path.md).
m_V and spin-3 V(R)-screening are DEAD ENDS (both phases massive; spin-3 loop Casimir-crushed). The real
observables, all emitted by the GH_GUPD gh_string grid (su2_bt_B/grid/g_L{L}_k{k}_b{b}_{hot,cold}.out):

  Boundary #1 (confined <-> weak/deconfined) = sigma_fund KNEE (crosses ~0.3) / Polyakov; ~flat ~2.2 -> 2.24.
  Boundary #2 (-> Higgs) = the FREEZING beta_f, located by the hot-cold PLAQUETTE HYSTERESIS window
      (coexistence gap plaq_cold-plaq_hot > THR): beta_f = window midpoint. 1st-order for kappa >= kappa*.
  kappa < kappa*  : NO hysteresis -> CROSSOVER (FS-connected weak/Higgs), certified by chi_link FSS (no growth).
  Anchor: pure-2T beta_f -> 2.24 at kappa -> inf (extrapolation only).

  usage: su2_bt_master3.py [L=6]
"""
import sys, glob, re, os
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

L = int(sys.argv[1]) if len(sys.argv) > 1 else 6
GAP_THR = 0.05            # coexistence: |plaq_cold - plaq_hot| above this = hysteresis (1st-order)
KNEE = 0.30               # sigma_fund knee level (deconfinement)

def grab(t, pat):
    m = re.search(pat, t); return float(m.group(1)) if m else np.nan

def series(kf, st, key):                                         # kf = NUMERIC kappa (dedups '4' vs '4.0')
    d = {}
    for f in glob.glob(f'su2_bt_B/grid/g_L{L}_k*_b*_{st}.out'):
        mk = re.search(r'_k([\d.]+)_b', f)
        if not mk or abs(float(mk.group(1)) - kf) > 1e-6: continue
        t = open(f).read()
        if 'sigma_fund' not in t: continue
        b = float(re.search(r'_b([\d.]+)_', f).group(1))
        pat = {'pl': r'avg_plaquette = ([\d.]+)', 'sig': r'sigma_fund\s*=\s*([\d.]+)',
               'cl': r'chi_link = ([\d.eE+-]+)', 'P': r'P_fund_abs = ([\d.]+)'}[key]
        if b not in d or grab(t, pat) == grab(t, pat): d[b] = grab(t, pat)   # last/any non-nan
    return d

# unique NUMERIC kappas (merges 4 and 4.0)
kappas = sorted({round(float(re.search(r'_k([\d.]+)_b', f).group(1)), 4)
                 for f in glob.glob(f'su2_bt_B/grid/g_L{L}_k*_b*_hot.out')})
ktoks = kappas                                                   # loop over numeric kappas now

b1, b2, b2win, xover = {}, {}, {}, []
print(f'{"k":>5} {"deconf(knee)":>13} {"freeze beta_f":>14} {"hyst window":>16} {"chi_link_max":>13}')
for kt in ktoks:
    k = float(kt)
    sg = series(kt, 'hot', 'sig')                                 # boundary #1: sigma_fund knee (hot)
    knee = np.nan
    if sg:
        bs = np.array(sorted(sg)); sv = np.array([sg[b] for b in bs])
        for i in range(len(bs)-1):
            if sv[i] >= KNEE >= sv[i+1]:
                knee = bs[i] + (bs[i+1]-bs[i])*(sv[i]-KNEE)/(sv[i]-sv[i+1]); break
    b1[k] = knee
    # boundary #2: FREEZING beta_f via Maxwell EQUAL-AREA on the hot-cold plaq hysteresis (principled vs the
    # crude window midpoint). Thermodynamic integration: dF/dbeta = N_plaq(1-<plaq>), so F_hot-F_cold grows as
    # int (plaq_cold-plaq_hot) dbeta; the equal-AREA beta_f bisects the integrated gap (latent-heat-weighted
    # coexistence point), one number inside [cold-spinodal, hot-spinodal]. Robust where the window is wide.
    ph, pc = series(kt, 'hot', 'pl'), series(kt, 'cold', 'pl')
    bs = np.array(sorted(set(ph) & set(pc)))
    win = sorted(b for b in bs if pc[b]-ph[b] > GAP_THR)
    bf = np.nan
    if len(win) >= 1 and len(bs) >= 3:
        g = np.array([max(0.0, pc[b]-ph[b]) for b in bs])         # gap (cold-hot), clipped >=0
        area = np.concatenate([[0.0], np.cumsum(0.5*(g[1:]+g[:-1])*np.diff(bs))])
        tot = area[-1]
        if tot > 0.02:                                            # genuine hysteresis
            half = tot/2.0
            i = int(np.searchsorted(area, half))
            if 0 < i < len(bs):
                bf = bs[i-1] + (bs[i]-bs[i-1])*(half-area[i-1])/(area[i]-area[i-1])
    b2[k] = bf
    b2win[k] = (min(win), max(win)) if win else None             # the spinodal bracket (band)
    clmax = max(series(kt, 'hot', 'cl').values()) if series(kt, 'hot', 'cl') else np.nan
    if not win and not np.isnan(clmax):
        xover.append(k)
    ws = f'[{min(win):.2f},{max(win):.2f}]' if win else 'none(xover?)'
    f = lambda x: f'{x:.3f}' if x == x else '   --'
    print(f'{k:>5} {f(knee):>13} {f(bf):>14} {ws:>16} {clmax:>13.2f}')

# ---- kscan: kappa_c(beta) from fixed-beta scans (the weak<->Higgs cut), su2_bt_B/kscan/ ----
def kscan_kc():
    # boundary #2 from fixed-beta kappa-scans. The FREEZING is a MATTER transition: at high beta the gauge is
    # already weakly coupled so the PLAQUETTE barely jumps -- L_link (the matter order param) is the sensitive
    # probe. Detect: (a) 1st-order = hot-cold HYSTERESIS in plaq OR L_link (gap>0.04); else (b) past the
    # critical endpoint the line CONTINUES as a weak/continuous transition -> locate by the steepest L_link
    # jump dL/dkappa (the inflection). This tracks boundary #2 to high beta and exposes where 1st-order ends.
    pts = []
    bset = sorted({re.search(r'_b([\d.]+)_', f).group(1)
                   for f in glob.glob('su2_bt_B/kscan/g_L6_k*_b*_hot.out')}, key=float)
    for bt in bset:
        rows = []
        for fh in glob.glob(f'su2_bt_B/kscan/g_L6_k*_b{bt}_hot.out'):
            kt = re.search(r'_k([\d.]+)_', fh).group(1)
            fc = fh.replace('_hot.out', '_cold.out')
            th = open(fh).read()
            if 'sigma_fund' not in th or not os.path.exists(fc): continue
            tc = open(fc).read()
            ph = grab(th, r'avg_plaquette = ([\d.]+)'); pc = grab(tc, r'avg_plaquette = ([\d.]+)')
            lh = grab(th, r'L_link = ([\d.]+)');        lc = grab(tc, r'L_link = ([\d.]+)')
            if ph != ph or pc != pc: continue
            gap = abs(pc - ph)
            if lh == lh and lc == lc: gap = max(gap, abs(lc - lh))
            lmean = 0.5 * (lh + lc) if (lh == lh and lc == lc) else float('nan')
            rows.append((float(kt), gap, lmean))
        rows.sort()
        if len(rows) < 2: continue
        hyst = [k for k, g, lm in rows if g > 0.04]               # coexistence (plaq OR L_link gap)
        if hyst:
            pts.append((float(bt), sum(hyst) / len(hyst), '1st'))  # 1st-order: mean coexistence kappa
            continue
        ks = [k for k, g, lm in rows]; lms = [lm for k, g, lm in rows]   # else: steepest L_link jump
        bi, bd = None, 0.0
        for i in range(len(ks) - 1):
            if lms[i] == lms[i] and lms[i+1] == lms[i+1]:
                d = (lms[i+1] - lms[i]) / (ks[i+1] - ks[i])
                if d > bd: bd, bi = d, i
        if bi is not None and bd > 0.30:                          # genuine sharp jump (vs ~0.13 background)
            pts.append((float(bt), 0.5 * (ks[bi] + ks[bi+1]), 'weak'))
    return pts
kc_pts = kscan_kc()
if kc_pts:
    print('\nkappa_c(beta) from fixed-beta kscan (weak<->Higgs); [1st]=hysteresis, [weak]=L_link inflection:')
    for b, kc, o in kc_pts: print(f'  beta={b}: kappa_c={kc:.2f} [{o}]')

# ---- plot ----
fig, ax = plt.subplots(figsize=(7.5, 6))
# #1 BULK GAUGE CROSSOVER = chi_plaq specific-heat PEAK (OBJECTIVE, threshold-free) -- RETIRES the sigma_fund
# 0.30 knee (its crossing swung 2.24->2.87 with the threshold alone). FSS-CONFIRMED a CROSSOVER not a transition:
# the chi_plaq peak HEIGHT saturates L6->L8 (x1.0) at k=0 and k=4, not ~V. Only the 'crossover' rows (k<=4) are
# boundary #1; above the triple #1 has MERGED into the #2 freezing line. Read from su2_bt_b1_peak.py output.
b1c_b, b1c_k, b1c_e = [], [], []
b1pk = f'su2_bt_B/b1_peak_L{L}.txt'
if os.path.exists(b1pk):
    for ln in open(b1pk):
        if ln.startswith('#') or not ln.strip(): continue
        p = ln.split()
        if p[6] == 'crossover' and float(p[0]) <= 4.0:
            b1c_k.append(float(p[0])); b1c_b.append(float(p[1])); b1c_e.append(float(p[2]) if p[2] != 'nan' else 0.0)
if b1c_b:
    o = np.argsort(b1c_k); kk = np.array(b1c_k)[o]; bb = np.array(b1c_b)[o]; ee = np.array(b1c_e)[o]
    bmean = float(np.mean(bb)); bsd = float(np.std(bb))
    ax.fill_betweenx([min(kk), max(kk)], bmean - max(bsd, 0.05), bmean + max(bsd, 0.05),
                     color='C0', alpha=0.12, zorder=0)
    ax.errorbar(bb, kk, xerr=ee, fmt='o-', color='C0', lw=1.2, ms=6, capsize=3,
                label=f'#1 gauge bulk CROSSOVER ($\\chi_{{plaq}}$ peak $\\approx${bmean:.2f}; FSS-confirmed crossover)')
# boundary #2 (weak<->Higgs FREEZING). VERDICT (adversarial verify workflow 2026-06-22): the two-sided LLR
# equal-weight beta_f at kappa=5-10 are EDGE ARTIFACTS -- the cold (e<=0.44) and hot (e>=0.46) half-branches
# are DISJOINT, so no van der Waals S-loop is sampled and the lnP minimum pins to the array edge (one basin
# underflows -> div0). No window/resid choice rescues it. The CANONICAL HYSTERESIS is the trustworthy line:
#   - descending branch k<=4.5: equal-area beta_f, clean & monotone, with spinodal-bracket error bars.
#   - high-kappa k>=5: 1st-order metastability (latent heat x V large) -> spinodal-bracket BAND, NOT a sharp
#     line; dashed central guide = equal-area midpoint (a likely lower bound; true beta_f biased higher w/ L).
#   - LLR k=12 IS well-posed but measures PURE-2T GAUGE DECONFINEMENT (matter frozen L_link~0.88 across the
#     whole window) -> a legitimate ->2.24 anchor, drawn as a DISTINCT marker, not a freezing-line continuation.
TRIPLE_K = 4.7                                                   # k<=this: clean equal-area line; above: band
hw = lambda k: (b2win[k][1] - b2win[k][0]) / 2.0 if b2win.get(k) else 0.0
k2lo = sorted(k for k in kappas if b2[k] == b2[k] and k <= TRIPLE_K)
if k2lo:
    ax.errorbar([b2[k] for k in k2lo], k2lo, xerr=[hw(k) for k in k2lo], fmt='s-', color='C3', lw=1.6,
                ms=6, capsize=3, label='#2 freezing $\\beta_f$ (hysteresis equal-area; bracket err)')
khi = sorted(k for k in kappas if k > TRIPLE_K and b2win.get(k))
for k in khi:                                                   # high-kappa: spinodal bracket band
    lo, hi = b2win[k]
    ax.plot([lo, hi], [k, k], '-', color='C3', alpha=0.30, lw=7, solid_capstyle='butt')
gx = [b2[k] for k in khi if b2[k] == b2[k]]; gy = [k for k in khi if b2[k] == b2[k]]
if gx: ax.plot(gx, gy, '--', color='C3', alpha=0.6, lw=1.2)    # dashed central guide through the band
if khi: ax.plot([], [], '-', color='C3', alpha=0.30, lw=7,
                label='#2 high-$\\kappa$ 1st-order metastability band (spinodal)')
# LLR k=12 anchor: pure-2T gauge deconfinement (matter frozen) -> anchors the ->2.24 approach (from above)
llr_fn = 'su2_bt_B/llr_fss/betaf_fss.txt'
if os.path.exists(llr_fn):
    for ln in open(llr_fn):
        if ln.startswith('#') or not ln.strip(): continue
        p = ln.split()
        if abs(float(p[0]) - 12.0) < 1e-6:
            bf12 = float(p[1])
            if bf12 == bf12:
                ax.plot(bf12, 12.0, 'h', color='magenta', ms=13, mec='k',
                        label='pure-2T gauge deconf. (LLR $L$=4, $\\kappa$=12, matter frozen)')
            break
if kc_pts:
    allp = sorted((b, kc) for b, kc, o in kc_pts)
    ax.plot([b for b, _ in allp], [kc for _, kc in allp], '-', color='C1', lw=0.8, alpha=0.5)  # guide
    fo = [(b, kc) for b, kc, o in kc_pts if o == '1st']
    wk = [(b, kc) for b, kc, o in kc_pts if o == 'weak']
    if fo: ax.plot([b for b, _ in fo], [kc for _, kc in fo], '^', color='C1', ms=8, mec='k',
                   label='#2 $\\kappa_c$ ($\\kappa$-scan, 1st-order coexistence)')
    if wk: ax.plot([b for b, _ in wk], [kc for _, kc in wk], 'v', color='C1', ms=8, mfc='none', mec='C1',
                   mew=1.6, label='#2 $\\kappa_c$ ($\\kappa$-scan, no resolved hyst. $\\to$ weak/cont.)')
    if fo and wk:                                                 # last hyst-resolved 1st-order beta
        bcep = max(b for b, _ in fo); kcep = [kc for b, kc in fo if b == bcep][0]
        ax.plot(bcep, kcep, 'P', color='gold', ms=14, mec='k',
                label=f'#2 last hyst-resolved 1st-order ($\\beta\\approx${bcep:g}); CEP UNDER L$_{{link}}$-histogram FSS')
# 2.24 is an EXTERNAL LITERATURE TICK (Gustafson-Lamm pure-2T), NOT a fitted value: our chi_plaq crossover sits
# at ~2.15 and the kappa->inf endpoint is unresolved at L=6 (data CONSISTENT WITH 2.24, do not derive it).
ax.plot(2.24, 12.5, '*', color='none', ms=18, mec='k', mew=1.5,
        label='pure-2T $\\beta$=2.24 (Gustafson-Lamm lit. tick; not fitted)')
ax.axvline(2.24, color='gray', ls=':', lw=0.8)
if xover:
    ax.axhspan(min(xover)-0.05, max(xover)+0.05, color='gold', alpha=0.12,
               label=f'crossover (no hyst): $\\kappa\\in${[round(x,1) for x in xover]}')
ax.set_xlabel('$\\beta$'); ax.set_ylabel('$\\kappa$')
ax.set_xlim(1.3, 4.3); ax.set_ylim(-0.3, 12.9)
ax.set_title(f'SU(2)$\\to$2T phase diagram (L={L}, INTERIM): #1 = $\\chi_{{plaq}}$ bulk crossover (~2.15, FSS-confirmed),\n#2 = freezing $\\beta_f$ (hysteresis); they MERGE above the triple. 2.24 = lit. tick. CEP under histogram FSS.')
ax.legend(fontsize=7.5, loc='upper left', bbox_to_anchor=(1.01, 1.0), framealpha=0.95)
ax.grid(alpha=0.3)
out = f'su2_bt_master3_L{L}.png'
fig.tight_layout(); fig.savefig(out, dpi=120, bbox_inches='tight')
print(f'\nwrote {out}   (triple = where #1 knee meets #2 freeze; crossover kappas: {[round(x,1) for x in xover]})')
