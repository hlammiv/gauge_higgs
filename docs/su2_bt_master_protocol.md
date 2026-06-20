# SU(2) -> 2T `bt_master` Protocol -- VETTED

Verdict: **ADOPT-WITH-FIXES**. The proposal's data backbone (one (β,κ) grid, hot+cold,
χ_plaq/plaquette freezing band, 2.24 anchor by extrapolation, no-mode_zq) is a faithful and
sound U(1)-analog. But three moves break the U(1) precedent and must be fixed before the run:
(1) it implicitly reads the 3-phase story off σ_fund TIERS, and σ_fund is monotone-smooth across
boundary #2; (2) it demotes LLR to optional, but SU(2)->2T has no exact Z_q link-jump, so hot/cold
hysteresis brackets two metastable spinodals whose gap need NOT contain β_f; (3) the frozen-tier
evidence on disk is non-equilibrium (acc=0.0000 stuck chains, empty L12 k8 files).

All data claims below were re-verified against `su2_bt_B/` on disk before writing.

---

## 1. CONFIRMED SOUND (keep as-is)

- **STEP 1 (one (β,κ) grid, HOT and COLD, gh_string emits σ_fund + plaq + Polyakov in one run).**
  Sound and necessary. gh_string verified to emit gauge-invariant `avg_plaquette` (Tr of a closed
  loop, NOT <φ> -- Elitzur-safe), `chi_plaq`, σ_fund (Creutz), AND `P_fund_abs` (Polyakov modulus,
  N-ality-1 valid because spin-3 is center-blind). Hot-start trap is real (hot k8 gives spurious
  σ~0.2 metastable confined; cold gives ~0.0004) so BOTH starts are mandatory.
- **STEP 2 boundary #1 (confined<->weak) = the σ_fund KNEE.** The knee crossing ~0.3 is a clean,
  ~κ-independent σ_fund feature (~2.2-2.3 at k0/k2/k4) and FSS-stable (L8->L12 at the 3 cited
  points does not shrink toward a resolution floor). Keep the knee -- but corroborate it (fix F1).
- **STEP 3 boundary #2 (weak<->frozen) = the χ_plaq peak / plaquette jump.** This is the CORRECT
  locator. χ_plaq spikes verified on disk: 131.89 (k4@b2.6), 46.99 (k6@b2.3), 21.35 (k8@b2.6);
  plaq jump 0.673->0.801 (k4 b2.5->2.6). First-order is real. This is the soundest part.
- **STEP 4 κ->∞ anchor = pure-2T β_f=2.24 (GLL) by EXTRAPOLATION, never run pure-2T.** Correct
  target; honors the no-mode_zq directive. (Caveat: not yet demonstrated by data -- see §3.)
- **STEP 5 triple point reported as a REGION.** Correct framing.
- **STEP 6 error = |v_hot - v_cold| spread.** Sound ONLY at low κ / boundary #1 where hot and cold
  demonstrably agree. NOT valid across the first-order line (fix F4).
- **STEP 7 demote LLR -- the *direction* of trimming the critical path is right for χ_plaq spinodal
  scan and 2D joint ρ(A,B); WRONG for LLR β_f (fix F3).**

---

## 2. REQUIRED FIXES

**F1 -- Re-assign observables per boundary; do NOT claim 3 σ_fund-separated phases.**
σ_fund is monotone-smooth across boundary #2 (VERIFIED: k0 with NO transition falls
0.604->0.162->0.083->0.060; k4 with freezing falls 0.567->0.135->0.0149->0.012 -- the SAME shape;
the "0.1 weak-coupling" value is a point on a falling curve, not a kinked plateau). So:
  - Boundary #1 (confined<->weak) = σ_fund KNEE **corroborated by the χ_plaq specific-heat peak**
    (the U(1) absolute-scale lesson: U(1) abandoned the σ_1 Creutz contour because the Creutz read
    +0.05-0.08 high, and moved boundary #1 to the χ_plaq peak). gh_string Rmax=min(L/2,4) means the
    σ_fund plateau at L8 is over R∈{2,3,4} -- short-distance-contaminated, the same offset risk.
  - Boundary #2 (weak<->frozen) = χ_plaq peak + plaquette discontinuity ONLY, plus `P_fund_abs`
    as the independent deconfinement order parameter. State plainly: σ_fund carries NO information
    about boundary #2.

**F2 -- Reframe the GOAL as a HYPOTHESIS, not a presupposition.** At κ>=4 the intermediate tier and
the freezing onset overlap in β (k4 b2.4=0.135 sits where plaq is already 0.65; k6 b2.4=0.060 where
plaq~0.86). The weak-coupling WEDGE may PINCH OUT, giving 2 phases + a line instead of 3 phases +
triple point. The protocol must RUN the coincidence test (does the #1 knee meet the #2 band at the
same β for κ>=4?) and report whichever outcome the data gives. Do not assert a triple point a priori.

**F3 -- Keep LLR equal-weight Maxwell as the PRIMARY boundary-#2 LOCATOR (reverse STEP 7's demotion).**
The U(1) hysteresis precedent does NOT transfer: U(1) equilibrated both branches via von-Mises
heatbath + the EXACT Z_q link-jump θ->θ+2πm/q; SU(2)->2T has no exact link-jump (center-flip leaves
plaquettes invariant, so GH_GUPD does not move the gauge-action barrier). Hot/cold hysteresis
therefore BRACKETS two metastable spinodals whose gap need not contain β_f. The committed plan keeps
LLR P0/primary for exactly this reason. Division of labor:
  - hot/cold hysteresis -> BRACKET [β_hot, β_cold] (a metastability band, interim).
  - LLR equal-weight Maxwell (su2_llr + su2_llr_betaf.py) -> LOCATE β_f inside the bracket.
  - L8 LLR is HOLLOW (verified in committed plan: llr_L8_k4/k8 under-sampled "only 3 usable cells,
    need >=4"; llr_L8_k6 "NO equal-weight crossover"). So LLR must run at SMALL L (L4 validated:
    k4=2.2534/k5=1.7956/k6=1.9105/k8=2.1360 reproduced; L6 marginal) + 1/L FSS extrapolation,
    NOT at L8. LLR at L8 is not a free reuse.

**F4 -- Stop using |v_hot - v_cold| as the boundary error at high κ (STEP 6).** Across the
first-order line that spread IS the latent phase gap, not a statistical error bar (k4 b2.6: hot
plaq=0.801 vs cold=0.920 = the discontinuity, not resolution). Report:
  - the spinodal bracket [β_hot, β_cold] as a labeled metastability band, AND
  - the LLR-located β_f with its OWN jackknife error inside the bracket.
  Use |hot-cold| as a statistical error ONLY where hot and cold agree (low κ / boundary #1).

**F5 -- Fix the frozen-tier data before any σ_fund value from the frozen phase enters the diagram.**
VERIFIED defects: (a) all four `ghs_L8cold_*_k8.out` have acceptance=0.0000 (pure-HMC, no GH_GUPD --
stuck cold-pinned branch; the σ~0.0004 frozen-tier headline is non-equilibrium); (b) all four
`ghs_L12_b*_k8.out` are 0-byte EMPTY (the L12 frozen column has NO data); (c) every `B_L8cold_*` in
the freezing strip has acceptance=0.0000, <exp(-dH)>=0.00000 (cold branch never moved). Re-run the
cold grid WITH GH_GUPD (gh_string supports it: `GH_GUPD="ncenter,nhb,nmetro[,width,hits]"` +
`GH_COLD`) and verify nonzero acceptance + autocorrelation control before quoting. Guard STEP 8's
cold-grid completion against cold-pinning exactly as hot pins on the confined branch. Note: GH_GUPD
will NOT tunnel the first-order barrier (center-flip is plaquette-invariant) -- it only decorrelates
WITHIN a branch; tunneling is LLR's job (F3).

**F6 -- Route boundary-#2 measurements through gh_string, not the B_L8 point-driver.** VERIFIED: the
B_L8 point-driver files do NOT emit Polyakov; gh_string emits `P_fund_abs` + chi_P. Boundary #2
needs the independent deconfinement order parameter, so measure it with gh_string.

---

## 3. UNRESOLVED PHYSICS the protocol must settle

1. **Does the weak-coupling WEDGE pinch out?** At κ>=4 the intermediate σ_fund tier and the freezing
   onset overlap in β. Either 3 phases + triple region, OR 2 phases + a single line. This is the
   structural question the GOAL presupposes; it is NOT answered by current data. Resolve via the
   Stage-3 coincidence test (do the #1 knee and the #2 band meet at the same β for κ=4,5,6,8?).
2. **Does σ_fund resolve boundary #2? NO -- already settled by data (it is monotone-smooth).** The
   open part is the affirmative locator: confirm χ_plaq peak + plaquette jump + |P_fund| co-locate
   boundary #2 and that LLR β_f sits in the hot/cold bracket.
3. **Is the hot/cold band at L8 physical coexistence or a tunneling artifact?** VERIFIED it is a
   tunneling/branch-pinning artifact at high κ: the cold branch never moved (acc=0.0000), so the
   band is one equilibrating branch vs one dead chain. The band must be demoted to a BRACKET and
   β_f located by LLR. Open: where does β_f sit inside the bracket, and does it converge to 2.24
   as κ->∞ (L4 β_f is 2.14-2.25, BELOW 2.24 and NON-MONOTONE in κ -- convergence is a hypothesis,
   not a measurement).
4. **Is the k8 χ_plaq peak even bracketed?** VERIFIED NO: k8 chi_plaq rises monotonically
   0.99->3.07->10.09->21.35 across b2.0->2.6 with b2.6 the LAST grid point -- the peak is past the
   edge. The grid must be extended in β at k8 (and likely k6) before boundary #2 is located there.

---

## 4. FINAL VETTED STAGING -- what to run, observable per boundary, what to DROP, in order

Boxes: **local = 20c / 7.5G usable (currently ~3G free, load ~3.6 -- light only)**;
**lenore = 32c / 121G (heavy MC, ASK before deploying, often shared with Hank)**.
Builds present: `build/gh_string`, `build/su2_llr`. Analyzer: `scripts/su2_llr_betaf.py`.

### DROP from the critical path
- χ_plaq spinodal scan as a *separate* product (χ_plaq peak is already emitted per gh_string point).
- 2D joint ρ(A,B) (not needed; β_f is a 1D-in-β problem at fixed κ).
- σ_fund as a boundary-#2 locator (blind by smoothness -- keep it ONLY for boundary #1).
- The acc=0.0000 cold ghs_L8cold_*_k8 and empty ghs_L12_*_k8 files -- delete/quarantine, do not quote.
- |v_hot - v_cold| as the boundary-#2 error bar (replace with bracket + LLR β_f, F4).
- Do NOT run pure-2T (no-mode_zq); 2.24 is reached by extrapolation only.

### Stage 0 -- REPAIR (local, cheap, blocking). ~half a day.
- Re-run the FROZEN cold grid at the k=8 (and k=6) freezing strip WITH GH_GUPD on gh_string
  (`GH_FROZEN=1 GH_COLD=1 GH_GUPD=4,1,2`), L8, verify acceptance>0 and tau_int controlled.
  This replaces the acc=0.0000 frozen-tier numbers. Local OMP=4 (per the parallel-sweep sweet spot),
  a handful of points.
- Output gate: nonzero acceptance + tau_int reported; otherwise the frozen σ_fund stays UNQUOTED.

### Stage 1 -- COMPLETE THE GRID (boundary #1 + boundary #2 brackets). lenore.
- gh_string FROZEN, spin-3, L8, HOT and COLD, κ grid {0,0.5,1,2,3,3.5,4,5,6,8}.
  We have 60 hot ghs + 4 cold; finish the COLD σ_fund/plaq grid (the missing cold points) and
  EXTEND β at k6,k8 past b2.6 (to ~b3.0) so the χ_plaq peak is bracketed (open physics #4).
- Observable per boundary:
    - boundary #1 = σ_fund KNEE (~0.3 crossing) CORROBORATED by χ_plaq peak.
    - boundary #2 = χ_plaq peak + plaquette jump + |P_fund| (all from gh_string).
- Sizing: L8 frozen points are cheap; run OMP=1 x many in parallel on lenore (32 single-thread
  jobs) for throughput. ~one scan, as the proposal states. ASK before deploying.

### Stage 2 -- LLR FREEZING LINE (boundary #2 LOCATOR, the load-bearing fix). local + lenore.
- su2_llr equal-weight Maxwell β_f at κ=4,5,6,8 with FSS L=4,6 (L4 reuse validated; L6 marginal --
  add replicas/cells). Run su2_llr_betaf.py (back-bend gate + equal-WEIGHT, NOT equal-height).
- DO NOT rely on L8 LLR (hollow: under-sampled / no crossover). Extrapolate β_f(1/L) -> κ->∞.
- Sizing: L4/L6 LLR are small; L4 local OMP=4, L6 on lenore. ~40 core-h per the committed plan.
- Output: β_f(κ) with jackknife error, placed INSIDE the hot/cold bracket from Stage 1; test
  convergence toward 2.24 as κ grows (open physics #3).

### Stage 3 -- COINCIDENCE / WEDGE test (settles the GOAL). analysis on Stage 1+2 output.
- For κ=4,5,6,8: does the #1 knee β coincide with the #2 (LLR β_f / χ_plaq) β?
    - If they separate -> 3 phases + triple REGION (report the region where #2 band meets #1 knee).
    - If they merge -> 2 phases + a single line (report that; the wedge pinched out).
- A few targeted L12 gh_string points ONLY where Stage 3 needs FSS confirmation of the knee
  (not a full L12 grid). lenore, OMP=4, latency-bound few-points mode.

### Reporting
- Master figure (su2_bt_master.py analog of u1f_master.py): boundary #1 = σ_fund-knee + χ_plaq-peak
  contour (with hot=cold error); boundary #2 = LLR β_f line with jackknife error + hot/cold bracket
  band as a SEPARATE shaded region (not the error bar); 2.24 anchor as an extrapolation target;
  triple point as a region IF Stage 3 shows separation.
