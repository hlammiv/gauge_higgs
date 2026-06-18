# SU(2)->2T LLR beta_f Validation Plan (decision-grade)

Scope: validate (or retire) the LLR-derived first-order gauge-freezing line beta_f(kappa) for
SU(2)->2T (spin-3, d=7 frozen |phi|=1 Higgs, D=4, L=8). The reported line
{k4=2.48, k5=2.06, k6=2.41, k8=3.01(pinned)} is non-monotonic and suspect. Confidence tags
(`[confirmed]/[likely]/[disputed]`) are weighted by the adversarial verdicts. INVESTIGATION ONLY
for this doc; runs below are PROPOSALS for lenore (32c/125GB, ~/higgs_gauge). The local 15GB box is
analysis-only (OOM risk).

Key files: `src/hmc/llr_hmc.hpp` (LLRWindow engine), `src/su2_llr.cpp` (driver),
`scripts/su2_llr_betaf.py` (Maxwell), `scripts/su2_llr_line.py` (line plotter),
data `su2_bt_B/llrms_L8_k{4,5,6,8}_s*.out`, reference `.llr_ref/{llr.cpp,llr2d.cpp}`.

---

## 1. VERIFIED DIAGNOSIS

The reported beta_f line is untrustworthy due to **three independent defects**, not one. Two are
genuine bugs; one is a misapplication; tuning is a fourth, lesser issue.

### D1 [confirmed] Soft harmonic restraint is a port divergence AND quantitatively too soft (tuning + bug)
- The reference (`.llr_ref/llr.cpp:208-215`) and llr2d (`:206-218`) use a **HARD truncated window**:
  out-of-window proposals are unconditionally rejected, in-window weight is plain `exp(-a*dE)`, no
  quadratic term. The user's own U(1) LLR (`src/u1/u1_llr.hpp:347-358, 543-558`) **also** uses a hard
  box-guard. The SU(N) port (`src/hmc/llr_hmc.hpp:54-58, 77-89, 188-194`) instead uses a SOFT
  harmonic penalty `V_w=(lw/2)(A-A0)^2` accepted on smooth Metropolis dH, with **no hard rejection on
  A anywhere**. 2 of 3 LLR codes in the repo are hard; only this port diverges. Verdict B: **refuted**
  the "faithful port" framing -- this IS a correctness-relevant divergence.
- The soft restraint is also **quantitatively too weak**: stabilizing the unstable middle branch needs
  `lw > |d^2(-ln rho)/dA^2| = |da1/dA|`. Measured `lw` (from headers hwfrac=0.70, lwfrac=12.0,
  n_plaq=24576): k4=2.78e-5, k5/k6=1.86e-5, k8=3.89e-5. Measured cold-branch `|da1/dA|` reaches
  2.2e-4 (k4), 3.0e-4 (k8). So `lw/|slope| ~ 0.13` -- ~8x too soft even vs the *stable* branch; the
  back-bend is steeper still. F''(A0)=lw-|ln rho''|<0 => A0 is a saddle, not a minimum => every cell
  slides downhill to its seeded branch. Verdict B: **confirmed, high confidence.**
- Important nuance [confirmed]: the failure is NOT the global-HMC-jump argument the header gives
  (`llr_hmc.hpp:9-14`). k5/k6/k8 use the **local heatbath** path (per-move dA=O(1)) and slide off just
  as badly (cold resid_e up to 0.247/0.254/0.175) as the HMC-path k4 (0.153). The failure tracks the
  lw-curvature deficit, not update step size. A hard window would confine regardless.

### D2 [confirmed] The Maxwell script returns a spurious beta_f even on perfect input (genuine algorithm bug)
- `scripts/su2_llr_betaf.py:39-58` computes the beta where the **argmax over the discrete A-grid** of
  `ln rho - beta*A` hops basins. This is equal-peak-**HEIGHT**, not the equal-**AREA** the docstring
  claims. Verdict E: **refuted** the "only-bad-input-fails" framing.
  - On a clean dense **monotone** a1(A) (pure crossover, no back-bend, no gap): returns a finite
    beta_f (~2.2-2.4), NOT `None`. The `None` path is effectively unreachable for concave ln P.
  - On a clean **asymmetric** back-bending a1(A): returns equal-height beta_f=2.727 vs true equal-area
    2.484 (lobe areas +96.7/-2695.8 at the code's answer). Equal-height==equal-area only for
    *symmetric* lobes -- which is why idealized symmetric tests passed.
- No root-count / no `sign(da1/dA)>0` / no actual equal-area-integral guard anywhere. The only guard
  (`su2_llr_line.py:36`, meanE<0.25 AND >0.35) tests *presence* of an ordered + a disordered cell, not
  a sampled barrier -- a crossover with one lone disordered cell passes it. Verdict E: **high.**

### D3 [confirmed-as-misapplication] beta_f is being located at kappa where the construction failed (k8), and the line mixes regimes
- 0 of 58 (verdict B: 0 of 100 incl. all seeds) mid-gap cells (e0 in [0.25,0.40]) ever confine
  (resid_e<0.05); minimum mid-gap resid_e=0.098, ~2x threshold. The coexistence density is
  **structurally never sampled** -- the two annealing passes never exchange configs in the gap
  (`su2_llr.cpp:133-138`), unlike the reference's meet-in-the-gap passes (`llr.cpp run_pass 256-274`).
- The resid filter (resid_max=0.06-0.10 in `su2_llr_line.py`) then **discards exactly the back-bend**
  the Maxwell integral needs, leaving two disjoint single-branch a1(e) curves. The reported beta_f is a
  **chord across an unsampled gap**, and which branch survives the filter varies erratically with
  kappa/seed -> the **non-monotonicity is a sampling artifact**, not physics. Verdict A: **confirmed**
  (mechanism dominant) but **partial** -- it is not "THE single root cause" (D2 is independent).
- acc_hmc is a uniform 0.95-1.00 across ALL cells including the failed gap cells -- a **false-positive
  health signal**. High acceptance + never-tunnels-off-branch.

### What is NOT wrong
- [confirmed] ln rho cumulative trapezoid integration (`su2_llr_betaf.py:41`) is correct.
- [confirmed] RM gain normalization 12/W^2 matches the reference. The two-phase FIND/AVERAGE +
  Polyak-Ruppert + tau-adaptive-K machinery is port-only and defensible, but **cannot** fix a
  saddle-point fixed point (it converges a1 to a branch slope while <A> is not even pinned to A0).
- [disputed -> rejected] "k4 (and low kappa) is physically a crossover, no transition." Verdict C:
  **partial/refuted on physics.** Independent canonical L8 data show k4 is the *strongest* first-order
  signal of all: chi_plaq peak 131.9 (vs 47 k6, 21 k8, ~0.3 at genuine crossovers k=0.5/1/2/3);
  plaq jump 0.673->0.801 at b2.5->2.6 with error inflating ~60x; tau_int(L_link) 4->57; a persistent
  hot/cold hysteresis gap 0.12-0.32 over b2.2-2.6. **k4 IS first-order**; only its *LLR beta_f* is
  untrustworthy. The crossover<->first-order endpoint is kappa* ~ 3-4 (low kappa genuinely crossover).

### Net
The LLR beta_f values should **NOT be quoted**. Root causes: (P0) soft-window port divergence + too-soft
lw (D1); (P0) equal-height-not-equal-area + no-back-bend-guard Maxwell bug (D2); (consequence)
unsampled coexistence gap -> chord artifact (D3). All three must be fixed before any beta_f is trusted.

---

## 2. THE PLAN -- four workstreams

Costing basis: L=8^4 SU(2) frozen-Higgs, n_plaq=24576. Heatbath path ~24x cheaper on the gauge sector.
Rough per-cell cost (NRM iters x K traj x nseed) at NRM=20,K=40,nseed=30 ~ 24k traj/cell;
L=4^4 is (4/8)^4 = 1/16 the volume per traj. lenore = 32 cores; run many low-thread jobs.

### (i) WS-A: 4^4 LLR-vs-canonical METHOD ANCHOR  [P0, decisive]
Goal: get a sampler-independent, restraint-free beta_f at a clean first-order kappa to anchor the
method. Verdict D: **partial** -- L=4 first-order is plausible and tunnelable *in principle*, but
- The "L8 doesn't tunnel" calibration was done with a **heatbath+center** updater
  (`B_L8_*` header: `n_center=2 n_hb=0 n_metro=2`), NOT plain HMC. Center-flip U->-U is the exact
  barrier-crosser for the center-blind spin-3 rep. A center-equipped sampler that still fails => the
  true barrier is *larger* than a plain-HMC calibration implies. So **use a tunneling-capable sampler
  (center-flip heatbath) for the L4 canonical anchor**, not plain HMC.
- sigma is a back-fit (DeltaF(L8)>~10 => sigma in [0.01,0.04] => DeltaF(L4)=DeltaF(L8)/8 ~ 1.3-5 kT
  via the **interface law DeltaF~2 sigma L^3**, NOT the L^4 volume sketch). At the low end L4 is in the
  rounded regime (no sharp equal-weight level); at the high end tunneling is rare (~1:160). So L4 may
  be a smeared anchor -- treat it as a sanity bracket, **add L=6 if L4 is too rounded.**

Steps:
1. Canonical L=4^4 center-flip-heatbath beta scan at **kappa=6** (cleanest two-branch LLR; primary)
   and **kappa=8** (where L8 LLR FAILED -> highest-value independent check; secondary). AVOID k4
   (borderline endpoint) and k5 (its canonical grid skipped the transition) as the anchor.
   - Build: existing canonical driver with `GH_FROZEN=1` + center-flip on (the `B_L8_*` campaign
     binary; `n_center=2`). Frozen spin-3 d=7 rep `general[6]`, mu2=0.113, couplings auto.
   - beta grid 2.20..2.70 step 0.02 (denser, <=0.02, near the jump); long runs from BOTH hot and cold
     starts; >= a few x10^4 traj/point for histogram statistics.
   - Deliverable: canonical plaquette **double-peak equal-weight** beta_f (reweight a single
     near-transition run, integrate the two basin areas -- NOT peak height). This is the gold value.
2. Run the **fixed LLR** (WS-B/WS-D output) at the SAME L=4, kappa=6,8 and extract beta_f.
3. Compare.

GO/NO-GO: LLR beta_f agrees with canonical equal-weight beta_f within combined error (target
|Delta beta| < 0.03, ~stat) at BOTH kappa. GO => method validated, proceed to L8 with confidence.
NO-GO => LLR construction still broken; do not produce an L8 line.

Cost: canonical L4 scan ~26 betas x 2 kappa x 2 starts x ~3-5 core-h (L4 cheap) ~ **300-500 core-h**.
LLR L4 anchor (post-fix) ~ **100-200 core-h**. If L4 too rounded, add L=6 canonical at k6 ~ **+800
core-h**. WS-A total ~ **0.5-1.5k core-h.**

### (ii) WS-B: resolve the .llr_ref PORT question (hard vs soft window) + fix  [P0, blocking]
Goal: replace the soft restraint with the reference's hard window on the path where it is enforceable.
This is the single bug most likely to break back-bend sampling.

Steps:
1. **Confirmed by inspection** (no run): ref+U(1) are hard; SU(N) port is soft (see D1). The port's
   stated reason (global HMC jumps) is real for the *MD path* only -- but k5/k6/k8 are heatbath
   (local, dA=O(1)), exactly where a hard window IS enforceable.
2. Implement a **hard reflective window on the heatbath path** in `gauge_sweep_llr`
   (`llr_hmc.hpp:172-199`): track `A_run`, reject any per-link proposal with `A_run+dA` outside
   `[A0-hw, A0+hw]` (mirror `u1_llr.hpp:543-558` inbox_new logic), in-window weight `exp(-a1*dA)`
   (no quadratic term). Add a greedy `driveIn` seed (accept iff |A_new-A0|<|A_run-A0|) to pull into
   the window (mirror ref `seed_window`). Keep the soft restraint as a fallback for the MD path under a
   flag.
3. Audit the **a1 sign convention** (ref windows bare S1=sum ReTr with weight exp(-a*S1); port windows
   A=sum(1-ReTr/N) with exp(-a1*A)). Verify a1 maps to +d ln rho/dA (sign-only; not obviously a bug).
4. Validate the hard-window heatbath against the reference numerically on a 1D toy or the U(1) hard-box
   code: a1(A) recovered on a known back-bend.

GO/NO-GO: with the hard window, mid-gap cells confine (resid_e<0.05) and a1(e) shows a genuine
**back-bend** (da1/dA>0 region) at k6/k8. GO => use hard-window LLR for all production. NO-GO (hard
window still slides at L8) => fall back to RECOMMENDATION abandon path.

Cost: implementation ~ analysis-only (local, no MC). Validation re-run of k6 at L8 ~ **150-300 core-h**.

### (iii) WS-C: first-order-vs-crossover MAP (locate beta_f ONLY where one exists) + Maxwell fix  [P0 for the script, decisive for line]
Goal: never run the Maxwell locator on a crossover; fix the script so it can't fake one.

Steps:
1. **Fix `su2_llr_betaf.py`** (analysis-only, local):
   - Replace equal-HEIGHT with **true equal-AREA**: at trial beta, integrate P=exp(ln rho - beta*A)
     over the low-A and high-A basins (split at the ln P local minimum, not the geometric midpoint
     Amid); solve for area_lo == area_hi.
   - Add a **back-bend gate**: require a1(A)=beta_f to have **3 roots** (S-shape) / a region with
     da1/dA>0. If a1 is monotone -> return `None` (crossover), do NOT emit a number.
   - Drop the geometric Amid (filter-sensitive); use the ln P barrier minimum.
   - Re-run the synthetic tests (monotone -> None; asymmetric back-bend -> matches independent
     equal-area solver) as regression checks.
2. **Map the transition order independently of LLR** from existing canonical L8 data
   (`su2_bt_B/B_L8_b*_k*.out`, analysis-only): per kappa, classify first-order (chi_plaq spike >> 1,
   plaq jump + error inflation, tau_int(L_link) explosion, hot/cold hysteresis gap) vs crossover
   (flat chi_plaq ~ 0.3, no hysteresis). Already supports: crossover k<=~3; first-order k4 (strongest),
   k6, k8; k5 grid-gapped (needs denser canonical betas before any beta_f). Output a kappa-order table.
3. Only locate beta_f (LLR or canonical) at the **first-order** kappa from step 2.

GO/NO-GO: fixed script returns `None` on a monotone synthetic AND reproduces the independent
equal-area beta on an asymmetric synthetic. GO => script trustworthy. (Cheap, do FIRST.)

Cost: script fix + synthetic tests + canonical re-analysis = **analysis-only, ~0 core-h** (local box ok).
Optional denser canonical L8 k5 grid to fill the missed transition ~ **200-400 core-h** (lenore).

### (iv) WS-D: restraint-stiffness / cell-width study at 8^4 (heatbath)  [P1, tuning -- only after WS-B/WS-A GO]
Goal: if the hard window is NOT adopted (or as a cross-check), find lwfrac/hwfrac that actually pin the
back-bend.

Steps:
1. Stiffness scan at **k6, L8, heatbath**: lwfrac in {12 (current), 60, 300, 1500} (target
   lw > 5-10x max|da1/dA|, i.e. lwfrac up by 1-2 orders). Hold hwfrac=0.70, 1 seed each, NRM=20.
   - `GH_FROZEN=1 GH_LLR_HEATBATH=1 ./build/su2_llr general[6] 8 6.0 0.113 auto 0.06 0.48 12 0.70 40 20 0.5 24 30 <lwfrac>`
     (lwfrac is arg 15).
2. Cell-width scan: hwfrac in {0.70, 0.45, 0.30} at fixed best lwfrac (narrower cell => locally convex
   well, |ln rho''|*hw sub-linear) and ncells {12, 20} so cells overlap.
3. Diagnostic: per cell, require resid_e<0.05 AND that mid-gap cells (e0 in [0.25,0.40]) confine; plot
   sampled-A histogram per cell to confirm unimodal AT A0 (not bimodal-on-branches). Require adjacent
   cells' A-histograms to overlap and bracket A0.
4. Cross-check: at the best (lwfrac,hwfrac), does a1(e) back-bend and does beta_f(k6) match the WS-A
   canonical anchor?

GO/NO-GO: a (lwfrac,hwfrac) exists where ALL mid-gap cells confine (resid_e<0.05) and a1(e) back-bends.
GO => adopt for production line. NO-GO => soft restraint is unsalvageable at L8; hard window (WS-B) only.

Cost: ~6 configs x ~150-300 core-h ~ **1-2k core-h** (heatbath, L8).

---

## 3. SEQUENCING (cheapest-decisive-first; dependency-ordered)

1. **WS-C step 1 (Maxwell script fix + synthetic regression)** -- FREE, local, ~0 core-h. Blocks every
   downstream beta_f number. Do FIRST: without it, even perfect sampling yields a fake beta_f.
2. **WS-C step 2 (canonical order map from existing L8 data)** -- FREE, local. Defines WHERE a beta_f
   even exists. Blocks the choice of anchor kappa.
3. **WS-B (hard-window port fix)** -- implementation is local/free; pick k6 from step 2. Blocks whether
   we sample the back-bend at all.
4. **WS-A (4^4 canonical anchor at k6,k8)** -- lenore, ~0.5-1.5k core-h. The decisive method validation;
   depends on WS-C (script) being trustworthy and ideally WS-B (an LLR to compare). Run the **canonical
   L4 scan in parallel** with WS-B implementation (it needs no LLR fix); compare once WS-B lands.
5. **WS-D (8^4 stiffness/width)** -- lenore, ~1-2k core-h. ONLY if WS-A GO and we want the soft path as a
   cross-check, OR if WS-B hard window fails at L8. Lowest priority.

Critical path to a decision: 1 -> 2 -> (3 + 4 in parallel) -> GO/NO-GO on the whole LLR line.
Cheapest decisive milestone: steps 1-2 (free) already tell us the current line is built from a buggy
script on a mis-mapped order; the L4 anchor (step 4) is the binding empirical test.

---

## 4. RECOMMENDATION

**PROCEED WITH FIXES** -- but gate the LLR line on the L4 anchor (WS-A) passing, and in the meantime
report the BT freezing line from the **independent canonical hysteresis brackets + the pure-2T 2.24
endpoint**, NOT the current LLR numbers.

Rationale:
- The defects are **real and fixable**, not fundamental: (D2) the Maxwell bug is a pure analysis fix
  (free); (D1) the hard-window port is a known-good mechanism already present in 2 of 3 repo LLR codes
  (low-risk port); (D3) is a consequence of D1. LLR is still the only tool that can resolve a *precise*
  beta_f on a line plain HMC cannot tunnel, so it is worth fixing rather than abandoning.
- BUT the current numbers must be retired immediately, and we must not over-claim before WS-A. The
  honest interim deliverable already exists in `su2_llr_line.py`: the hot/cold **hysteresis coexistence
  band** {k4:(2.2,2.6), k5:(2.2,2.6), k6:(2.2,2.4), k8:(2.2,2.6)} from `B_L8_*` vs `B_L8cold_*`, plus
  the pure-2T endpoint beta_f=2.24, plus the order map (crossover k<=~3; first-order k4/6/8). That is a
  defensible figure NOW without quoting a single LLR beta_f.

P0 / blocking fixes (all required before ANY LLR beta_f is quoted):
- **P0-1 (WS-C):** fix `su2_llr_betaf.py` to do true equal-AREA + a 3-root/back-bend gate (return None on
  monotone). Without this every beta_f is suspect even with perfect sampling.
- **P0-2 (WS-B):** reinstate the reference HARD reflective window on the heatbath path (+ driveIn seed).
- **P0-3 (WS-A):** the 4^4 center-flip-heatbath canonical anchor at k6 (primary) and k8 (secondary) is
  the binding GO/NO-GO. Use a tunneling-capable sampler, NOT plain HMC, and report equal-weight (area)
  beta_f, not peak height.

P1 (tuning, not blocking): WS-D stiffness/width study -- only as a soft-path cross-check or fallback.

ABANDON path (trigger): if after P0-1..P0-3 the WS-A anchor still shows |Delta beta| > ~0.05 between LLR
and canonical at L4 (and L6 if added), retire LLR for the BT line and publish the crossover->first-order
story with the hysteresis brackets + 2.24 endpoint + order map only. That figure is already supported by
LLR-independent canonical data and survives every verdict.

---

## 5. RESIDUAL RISKS (what could still be wrong even if the plan succeeds)

1. **L4 too rounded to anchor** [likely, medium impact]: if DeltaF(L4) ~ 1-2 kT, coexistence is
   smeared (Borgs-Kotecky rounding) and there is no sharp equal-weight beta_f to match -- the anchor
   becomes a fuzzy bracket. Mitigation: add L=6 canonical at k6 (interface law DeltaF~2 sigma L^3
   => 8/27 of L8) as a second anchor; cost budgeted in WS-A.
2. **Center-flip sampler != HMC physics** [confirmed-relevant, medium]: the canonical anchor uses a
   center-flip heatbath because plain HMC can't tunnel. If the center flip subtly biases the
   equal-weight level (it shouldn't for a center-blind rep where dS_H=0 exactly, but the gauge action
   is not center-blind), the "gold standard" is itself sampler-dependent. Mitigation: cross-check the
   anchor with a second tunneling sampler (e.g. multicanonical-in-A at L4) -- they must agree.
3. **Equal-WEIGHT != the experimentally relevant transition at finite L** [likely, low]: even a correct
   equal-area beta_f is the infinite-time coexistence level; finite-L pseudo-transition betas
   (susceptibility-peak, Binder) differ by O(1/V). For an L8 line this O(1/V) offset is a systematic we
   must quote, not hide.
4. **Hard window may still need driveIn tuning at L8 deep-kappa** [possible, low]: at k8 the back-bend
   curvature is largest; even a hard window needs the seed to reach the gap. If driveIn stalls (ref's
   own `run_pass` can stall before frozen windows), we inherit the reference's known limitation.
   Mitigation: the meet-in-the-gap two-pass seeding (ref `run_pass dir=+1/-1`) must be ported too, not
   just the window -- the port's non-meeting passes (su2_llr.cpp:133-138) are a separate seeding defect.
5. **kappa* endpoint** [likely, low for the line]: k4 is borderline (strongest spike but near the
   crossover endpoint). The line near kappa*~3-4 will be intrinsically ill-defined (latent heat -> 0);
   any beta_f there has a real physical uncertainty, not just numerical. Report the endpoint as a
   region, not a point.
6. **Matter sector unvalidated against any reference** [confirmed, low]: the ref is pure gauge; the
   frozen-Higgs coupling path (scalar_hmc, A phi-independent) has no reference cross-check. A is
   phi-independent so this should not touch beta_f, but it is an untested code path under the LLR.
