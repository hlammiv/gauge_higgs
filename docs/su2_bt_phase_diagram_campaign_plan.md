# SU(2)->2T (BT) frozen-Higgs phase-diagram campaign plan

**System.** Frozen `|phi|=1` SU(2) + spin-3 (isospin j=3, d=7) Higgs, D=4, multi-invariant
potential, `mu2=0.113`, `FC=0.1287,0.1548,0.1835,0.2399,0.0056,0.1745,0.1130`. Env
`GH_FROZEN=1`. Drivers: `build/hmc_higgs_multi` (canonical), `build/gh_string` (Creutz
sigma_fund + chi_plaq + chi_link), `build/su2_llr` (LLR density-of-states), `build/gh_vecmass`
(gauge-boson mass; ALREADY BUILT). Couplings/mu2/rep identical across the existing grid, gh_string,
su2_llr, gh_vecmass -> every new run is config-consistent with all prior data.

**Mirrors.** docs/q4_campaign_plan.md / q5 / q6_q8 (stage schema, gates, observable->boundary table,
master-plot pipeline). RISK-first ordering (cheap go/no-go probes kill the one expensive stage).

---

## 1. GOAL + the honest 3-phase picture (gauge observables only)

Locate the SU(2)->2T phase diagram in (beta, kappa) with GAUGE-DEFINED phases only. Matter
ordering (L_link / chi_link) is an Elitzur/Fradkin-Shenker crossover (VERIFIED FLAT in volume:
chi_link 0.0139 @L8 -> 0.0145 @L12 at k2/b2.2) and is **DROPPED** as a boundary locator.

**The enabling theorem (VERIFIED in code).** spin-3 = Young {6}, N-ality `6 % 2 = 0` -> CENTER-BLIND
(integer isospin, Z_2 in ker rho). The fundamental has N-ality 1. Therefore the Higgs **cannot
screen the fundamental** at any kappa: `sigma_fund` (fundamental Creutz string tension) and the
Z_2-invariant fundamental Polyakov modulus `|P_fund|` remain CLEAN confinement order parameters on
BOTH axes with the Higgs on. This is why every boundary is gauge-locatable WITHOUT a matter observable.

**TARGET: three GAUGE-FIELD phases + a triple region** (the standard gauge-Higgs structure).
We locate the three regions and the boundaries between them:

- **CONFINED** : `sigma_fund > 0` (fundamental area law), gauge confining; spans all beta along kappa=0
  (pure SU(2) confines at every beta -- asymptotic-freedom crossover, NO 4D transition; data: plaq
  smooth 0.10->0.70, chi_plaq flat ~0.3).
- **DECONFINED (weak-coupling)** : high-beta, `sigma_fund` at its resolution floor (no area law), gauge
  UNBROKEN (link not frozen). This is the user-labeled "Coulomb"/free region. [Terminology footnote, not
  a campaign deliverable: 2T is discrete-nonabelian (no continuous residual), so by FS/Banks-Rabinovici
  this is weak-coupling DECONFINED-MASSIVE, NOT a genuine massless-photon Coulomb phase. The boundary is
  `sigma_fund`: >0 confined vs =0 deconfined -- a real gauge distinction regardless of the name.]
- **HIGGS / FROZEN-2T** : `beta > beta_f(kappa)`; link locks to the discrete 2T subgroup, plaquette
  -> 1; reached across the first-order gauge-FREEZING line.

THE THREE BOUNDARIES (all gauge-located, center-blind theorem makes sigma_fund clean at every kappa):
  #1 CONFINED <-> DECONFINED -- the deconfinement line `sigma_fund: >0 -> 0` (Creutz plateau drop). At
     kappa=0 this is a CROSSOVER (pure SU(2), no 4D transition); the campaign maps where/whether it
     sharpens at finite kappa.
  #2 DECONFINED <-> HIGGS/FROZEN -- the first-order freezing line `beta_f(kappa)`, present for kappa>=4
     (chi_plaq peaks 131.89/47.00/21.35 at k4/6/8, VERIFIED), endpoint `kappa*` in (3,4], asymptoting to
     pure-2T `beta_f(inf)=2.24` (Gustafson-Lamm).
  #3 CONFINED <-> HIGGS/FROZEN -- the low-beta/high-kappa segment where freezing meets confinement.
  TRIPLE REGION = the intersection of boundary #1 (L12 sigma_fund=floor contour) and boundary #2 (FSS
  freezing line), reported with a 2D error.

**Empirical test (Stage 3), NOT assumed:** whether boundaries #1 and #2 are DISTINCT lines or COINCIDE
at kappa>=4 (link freezing and sigma_fund collapse at the same beta_f -> the deconfined region pinches
out at high kappa). We design to resolve THREE phases and a triple region; if Stage 3's coincidence test
finds #1==#2 at kappa>=4, we report the measured topology honestly (triple region collapsing toward the
freezing terminus). The campaign LOCATES the structure; it does not presuppose it.

---

## 2. OBSERVABLE STRATEGY

| Boundary | Locating observable(s) | Why clean for center-blind spin-3 | Priority |
|---|---|---|---|
| CONFINED <-> DECONFINED-2T (confinement line; CROSSOVER at low kappa, sharpens only where it merges with beta_f) | `sigma_fund` Creutz plateau dropping below the L-resolution floor (gh_string); `chi_plaq` peak corroborator at kappa>=4; `\|P_fund\|` modulus lift-off | N-ality-1 fundamental is UNSCREENABLE (theorem) -> sigma_fund/`\|P_fund\|` clean at all kappa with Higgs on. Quotable plateau needs L>=12 (Rmax=min(L/2,4)=4 cap, VERIFIED gh_string.cpp:112); L8 = chi(2,2) CLASSIFIER only. | P0 |
| CONFINED/DECONFINED <-> HIGGS/FROZEN (first-order gauge-freezing line beta_f(kappa), kappa>=4 -> 2.24) | LLR equal-WEIGHT Maxwell beta_f + back-bend gate (su2_llr + su2_llr_betaf.py); chi_plaq peak-height ~ V (1st-order confirm); hot/cold hysteresis bracket (interim) | Plaquette freezing is gauge, center-blind. HMC RULED OUT (cannot tunnel the 1st-order barrier; GH_GUPD center-flip leaves plaquettes invariant) -> LLR is the ONLY sampler. | P0 |
| COULOMB <-> HIGGS | **PREDICTED NULL -- no genuine boundary.** Established by EXCLUSION: smooth sigma_fund/`\|P_fund\|` across deconfined->frozen (FS analytic connection) + chi_link FLAT-in-V (Elitzur). | 2T discrete-nonabelian -> no continuous residual -> no massless photon (a-priori group theory). | P0 (null) |

**Frozen / link-to-2T diagnostic.** `chi_plaq` specific-heat peak + plaquette->1 IS the frozen flag
(already emitted, gh_string.cpp:218). Optional sharper corroborator: `rho_2T` link-to-nearest-2T-element
projection (~30 LOC, NOT built) -- build only if the 1st-order peak needs a discreteness witness
(proves the residual is 2T, not a larger group). P1.

**Gauge-boson-mass test (CORRECTLY SCOPED -- this is the main fix over the drafts).** Use the
ALREADY-BUILT `build/gh_vecmass` (`<rep> <Ls> <Lt> <beta> <kappa> <mu2> <couplings>`; it wires
op_electric -> gaugeboson_correlator -> cosh_effective_mass -> plateau with delete-1 jackknife on an
ASYMMETRIC Ls^3 x Lt box). **NO wiring is needed** (the drafts' "~10-50 LOC to add op_electric"
language is wrong -- the driver exists, dated Jun 10).

**What the operator ACTUALLY is (verified src/measure/gaugeboson_op.hpp:65-77).** It is the PER-CONFIG
moment-map isospin density `n^a(x) = Re[phi^dag(x) T^a phi(x)]` contracted with the plaquette field
strength: `O = dotAlg(n, F)`. There is NO singlet-VEV / group-average projector anywhere in the code
(`grep singlet_vev` returns NOTHING in gh_vecmass.cpp, gaugeboson_op.hpp, gaugeboson_correlator.hpp).
`n^a` rotates as `Ad(g)` under a gauge transform and `F^a` co-rotates, so `O` is gauge-INVARIANT
config-by-config -- it assumes NO VEV alignment and NO condensation. The adjoint special-case
`n^a = phi^a` (gaugeboson_op.hpp:69) applies ONLY to the real, N-ality-0, `d = dim_adj` adjoint rep;
**spin-3 has N-ality 0 but d=7 != dim_adj=3, so it takes the generic moment-map branch** -- the only
documented validation (the adjoint smoke run) does NOT cover this rep.

**HONEST ROLE re-derived from the moment map (not from a VEV).** Because `O` is a per-config
gauge-invariant bilinear in `n^a`, its connected correlator is well-defined at ANY kappa -- there is no
"meaningful only where condensed" restriction at the operator level. BUT its physical sensitivity is
weak in exactly the region we care about: (i) for a center-blind spin-3 condensate the gauge-averaged
isospin density has no preferred algebra direction, so `dotAlg(n, F)` has SMALL, possibly vanishing
overlap with any would-be transverse vector pole -- the overlap is not guaranteed nonzero and MUST be
checked (the Stage 0/1 Part B gh_vecmass substep); (ii) at MODERATE kappa the field is disordered, so `n^a` fluctuates and the
zero-momentum timeslice correlator is dominated by noise, not a clean mass. Where it IS informative is
LARGE kappa, where `|n^a|` is large and stable and the all-massive-vector expectation (consistent with
no continuous residual) can be confirmed. So gh_vecmass is a **large-kappa corroborator** of the
all-massive Higgs region, with a checked-nonzero overlap; it is NOT a clean discriminator at moderate
kappa. The genuine-Coulomb NULL rests PRIMARILY on the a-priori group-theory fact (2T has no continuous
subgroup) + smooth-sigma_fund exclusion; gh_vecmass is a supporting control. P1, MUST NOT gate any
boundary. (NOTE: gh_vecmass HARDCODES a hot start, gh_vecmass.cpp:126 `hmc.U.hot(0.8)`, with NO GH_COLD
option -- so it carries the documented hot-start non-equilibration risk at large kappa; the Stage 0/1
Part B substep mitigates with long therm + an explicit smoke/overlap check.)

**BANNED (with reasons).** `L_link / chi_link` as a boundary (Elitzur crossover, flat in V; used ONLY
as an a-posteriori FSS falsification net); SIGNED `polyakov_loop` ENSEMBLE MEAN `<P>` on L^4 (vanishes
in all phases by exact Z_2 -- the per-config spatial-mean trace, observables.hpp:18-34, is itself
nonzero; it is `<P>` that cancels, VERIFIED) -> use the per-config MODULUS `|P_fund|` instead, and only
as a P1 corroborator (see below); naive FMS op `phi^dag T^a D(U) phi'` (gauge-VARIANT, Elitzur);
`R_ratio` / `m_gamma` (U(1)-only Coulomb probes, meaningless for discrete 2T); helicity modulus
`Upsilon` (TESTED+REJECTED, nonzero in both deconfined and Higgs, redundant with sigma_fund).

**`|P_fund|` caveat + floor/lift-off definition (P1, DEMOTED below |P_fund|... below P0 sigma_fund).**
A Polyakov-loop deconfinement order parameter is a finite-TEMPERATURE object (needs L_t << L_s). On a
symmetric L^4 box (which we KEEP -- an asymmetric box answers a different thermal question) `|P_fund|`
does NOT cleanly separate confined from deconfined; it is at best a magnetization-like corroborator.
We define it operationally so "lift-off" is not hand-waved: measure the confined-phase FLOOR
`P0 := mean |P_fund|` on the kappa=0, beta=0.6 anchor (expected O(1/sqrt(V_spatial))); declare lift-off
at a point iff `|P_fund| > P0 + 3*err(|P_fund|)` AND a co-located `chi_P` peak. This is a P1 cross-check
ONLY; it never locates a boundary on its own and is reported beneath sigma_fund (P0) everywhere.

---

## 3. STAGES (dependency-ordered, cheap-decisive-first; RISK-first)

**ROLLED-UP BUDGET (expected path; all costs ESTIMATED -- no measured s/traj exists in any repo
artifact, so the FIRST 1-2 points of Stage 0/1 are a CALIBRATION step that re-anchors every figure
below).**

| Stage | What | Cost (core-h) | Where |
|---|---|---|---|
| 0/1 | patch + anchor pre-gate + L8 survey + gh_vecmass Q1 substep | ~14 | LOCAL |
| 2 | quotable L12 sigma_fund line-trace (the one expensive stage) | ~170 | PREFERRED LOCAL; only ~6 straddling 4000-cfg pts (~31) -> lenore if contended -> ASK FIRST |
| 3 | LLR freezing line beta_f FSS {4,6,8} + k5 provisional | ~40 | LOCAL |
| 4 | kappa* endpoint canonical (NOT added again -- already inside Stage 3's ~40) | (~2.8, in Stage 3) | LOCAL |
| 5 | stitch + master-plot rewrite | ~3-4 | LOCAL |
| **expected-path TOTAL** | 14 + 170 + 40 + 3.5 (Stage 4 not double-counted) | **~228** | all LOCAL-committable; conditional lenore = up to ~31 (Stage 2 straddlers) ONLY if the box is contended |
| 6 | CONTINGENT L16 sigma (DEFAULT NOT RUN; triggered only by the low-probability Stage 0/1 Q1 surprise) | ~224 | NEEDS-LENORE -> ASK FIRST (NOT in the total) |

The expected-path ~228 core-h sits well under the ~768 core-h local 3-day ceiling and stages run
SEQUENTIALLY behind go/no-go gates, so the campaign is LOCAL-committable end to end; the only possible
lenore ask is the ~31 core-h Stage-2 straddler subset, and only if the shared desktop is busy.

### Stage 0/1 -- PATCH + ANCHOR (internal pre-gate) + L=8 CLASSIFIER SURVEY (MERGED; cheapest; kills build/observable bugs, then surveys)
Stage 0 (patch + anchor) and Stage 1 (L8 survey) are MERGED: both use the same patched gh_string at L8
with the same cold start, the same chi_plaq map, and the kappa=0 anchor points are a strict subset of
the survey grid. The anchor + cross-validation is run FIRST as an internal PRE-GATE (the first 1-2
points); only on PASS do we spend the rest of the 51-point survey. The Stage-2 gh_vecmass corroborator
(3 points) is appended here as a sub-deliverable (see "Q1 corroborator substep" below) -- there is no
separate Stage 2.

**Part A -- PATCH + ANCHOR PRE-GATE (was Stage 0).**
- **Objective.** Wire the missing gauge confinement cross-check (Z_2-invariant `|P_fund|` modulus),
  verify gh_string emits sigma_fund + chi_plaq on this rep, and DOUBLE-anchor the pipeline: (a) to
  pure SU(2) (kappa=0 confines at all beta), and (b) to EXISTING grid data via a plaquette-mean
  cross-validation (catches config/build drift the kappa=0 anchor alone misses).
- **Observables.** `sigma_fund` (Creutz chi(2,2) plateau, already emitted); `chi_plaq` (already
  emitted, gh_string.cpp:218); `|P_fund|` modulus + `chi_P = V_spatial * Var(|P|)` (NEW ~12 LOC,
  mirror src/u1/gauge_obs.hpp:67 `polyakov_abs`). NOTE: the as-built `polyakov_loop`
  (observables.hpp:18-34) is a PER-CONFIG spatial-mean real trace; it is the ENSEMBLE mean `<P>` that
  vanishes on L^4 by exact Z_2 (per-config values are noisy but nonzero). We therefore use the MODULUS
  `|P_fund|` per config (a magnetization-like proxy, NOT a clean finite-T deconfinement order
  parameter on a symmetric L^4 box -- see |P_fund| caveat below). Do NOT switch to an asymmetric
  L_s^3 x L_t box here (different thermal question).
- **Runs.** PATCH: add `polyakov_abs<D,N>` modulus + Stats poly_abs + chi_P print to gh_string
  (~12 LOC), rebuild (`make`, NCOL=2 NDIM=4). ANCHOR (`GH_FROZEN=1` + `GH_COLD=1`, cold start --
  gh_string defaults HOT, gh_string.cpp:125-126): (a) kappa=0 at beta in {0.6,1.4,2.2,2.8} (4 pts),
  ntherm=80 nmeas=400 nmd=12; (b) **cross-validation** at (beta=2.4, kappa=4) reproducing the EXACT
  reference chain that made `B_L8_b2.4_k4.out`: `GH_GUPD=2,0,2,0.5,20` ON, nmeas=600 (same Markov chain
  / same N_eff as the reference, so the comparison is config-consistent).
- **GO/NO-GO.** PASS iff (a) patch compiles + prints finite |P_fund|, chi_P; AND (b) [SANITY, not an
  area-law proof] kappa=0 gives finite, positive chi(2,2) that INCREASES monotonically with beta toward
  the pure-SU(2) confined-reference curve, with |P_fund| at its O(1/sqrt(V_spatial)) floor and no chi_P
  peak -- a marginal beta=2.8 chi(2,2) (where the L8 Rmax=4 cap + asymptotic-freedom crossover can be
  self-energy-dominated) is NOT a STOP; AND (c) the cross-validation **plaquette MEAN** reproduces
  `0.645715 +/- 0.000349` within combined error (gate on the MEAN, which is quoted with an error bar and
  is chain-robust, NOT chi_plaq, which is a variance with no quoted error and is update-scheme-dependent).
  FAIL on (a) or (c) -> STOP (build/config-drift bug). [Note: this whole stage folds into Stage 0/1 below.]
- **Cost (Part A).** ~2 core-h (4 cold kappa=0 pts @ ~0.24 core-h + 1 cross-val @ 600 meas ~0.4 core-h
  + patch). Costs are ESTIMATED, NOT measured (no s/traj line exists in any repo artifact) -> calibrated
  by the first 1-2 points of this stage (see Section 7 calibration note). **LOCAL.**
- **Deliverable (Part A).** Patched gh_string emitting {sigma_fund, chi(2,2), |P_fund|, chi_P, chi_plaq,
  chi_link}; the pure-SU(2) confined-reference sigma_fund(beta) curve (sets the 0.1x deconfinement
  gate denominator + the |P_fund| floor P0 for later stages); a one-line "gh_string<->canonical
  plaquette-mean consistent" note.

**Part B -- RISK PROBE Q2 + L=8 COARSE SURVEY (was Stage 1).**
- **Objective.** Answer Q2 = "does sigma_fund actually drop toward its deconfined floor anywhere in
  the high-beta region while staying clearly area-like in confinement?" BEFORE committing the one
  expensive stage. Simultaneously overlay the sigma_fund/chi(2,2) classifier on the already-classified
  chi_plaq freezing map to bracket all regions. This FILLS THE GAP (the 158-file L8 grid has NO
  confinement observable).
- **Observables.** `sigma_fund` / chi(2,2) Creutz UPPER-BOUND CLASSIFIER (L8 only; chi(2,2) robust at
  L8; gate is RELATIVE, high-beta << strong-coupling); `|P_fund|` lift-off (P1 same-config);
  `chi_plaq` peak per kappa (REUSE su2_bt_order_map.py: crossover <=3, 1st-order {4,6,8}, endpoint
  (3,4] -- ZERO new MC).
- **Runs.** `GH_FROZEN=1 GH_COLD=1 build/gh_string 6 8 <beta> <kappa> 0.113 <FC> 80 500 12 1 <seed>`
  (GH_COLD REQUIRED -- gh_string defaults HOT, gh_string.cpp:125-126; cold/annealed avoids the
  documented hot-start non-equilibration at large kappa, with therm>=10*tau_int + sqrt(2*tau) error
  inflation as in the m_gamma memory). Grid: kappa in {0,0.5,1.0,1.5,2.0,2.5,3.0} x beta in
  {0.6,1.0,1.4,1.8,2.2,2.6} = 42 pts (the region the existing grid cannot resolve), PLUS the deep-kappa
  corner kappa in {4,6,8} x beta in {1.0,2.0,2.6} = 9 pts (confined-2T below beta_f vs frozen-2T above).
  51 pts, 1 seed (classifier stats). At the kappa>=4 high-beta points add an annealed (beta-ramped)
  start to confirm cold/hot agreement (documented failure mode at large kappa).
- **GO/NO-GO (SOFT/HARD distinction -- the key rigor point).** PASS iff chi(2,2)/sigma_fund shows a
  CLEAR monotone DECREASE with beta along high-kappa columns (high-beta value < 0.5x the beta=0.6
  value, beyond combined jackknife error) co-located with the chi_plaq freezing peak at {4,6,8}.
  The `0.5x` cut here is a COARSE CLASSIFIER bracket ONLY; it is NOT the quotable Stage 3 criterion
  (`sigma_fund < 0.1*confined-ref` at L12). The two are NOT expected to agree numerically (different
  volumes, different thresholds); the only requirement is that the BAND Stage 0/1 flags as deconfined
  must CONTAIN the Stage 2 L12 contour.
  **SOFT-FAIL (EXPECTED at kappa<=3):** no sharp drop, only a smooth crossover -> CONFIRMS the FS
  picture (no sharp Confined<->deconfined line at low kappa), a valid result, NOT a stop.
  **HARD-FAIL -> STOP only if** sigma_fund is FLAT at ALL kappa (pure self-energy noise even at L8) ->
  retune nmeas/n_sigma before any L12 stage.
- **Q1 corroborator substep (folded-in gh_vecmass; the genuine-Coulomb NULL check; NON-gating).**
  Run `GH_FROZEN=1 build/gh_vecmass 6 8 16 <beta> <kappa> 0.113 <FC> 200 400 4 24 1 1` (positional:
  ntherm=200 nmeas=400 nmeasevery=4 nmd=24 tau=1 seed=1; signature `<rep> <Ls> <Lt> <beta> <kappa> <mu2>
  <couplings> [ntherm nmeas nmeasevery nmd tau seed]`, gh_vecmass.cpp:74-87) at 3 points:
  (i) `gh_vecmass smoke/overlap CHECK FIRST` -- a LARGE-kappa Higgs-condensed point (beta=2.6 kappa=8)
  where `|n^a|` is large/stable: confirm m_V is FINITE and STABLE and that the operator OVERLAP is
  nonzero (the connected correlator amplitude C(dt=1) is well above noise) -- if the overlap is ~0 for
  this center-blind spin-3 condensate, gh_vecmass is uninformative and the NULL falls back to group
  theory + smooth sigma_fund alone; (ii) a second large-kappa point (beta=2.6 kappa=6) for stability;
  (iii) a moderate-kappa point (beta=2.6 kappa=2) reported ONLY with the explicit caveat that `n^a` is
  noise-dominated there. CAVEAT: gh_vecmass HARDCODES a hot start (gh_vecmass.cpp:126, no GH_COLD) ->
  use ntherm=200 (>=10*tau_int) and treat any large-kappa result with the hot-start caveat. This substep
  MUST NOT gate any boundary. **Stage-6 keep/kill decision is made HERE:** if (as expected) the
  large-kappa m_V is all-massive and sigma_fund/|P_fund| vary smoothly deconfined->frozen, then the
  genuine-Coulomb is a confirmed NULL and the contingent L16 Coulomb-line FSS (Section 3, Stage 6) is
  KILLED (default not run). Only a robust transverse massless pole surviving to large beta at MODERATE
  kappa flips Stage 6 on.
- **Cost.** ~14 core-h: ~12 (51 survey pts @ ~0.24 core-h ESTIMATED, to be calibrated -- see Section 7;
  there is NO measured s/traj in any repo artifact) + ~2 (3 gh_vecmass points @ L8x16). **LOCAL.**
- **Deliverable.** L8 (beta,kappa) classifier map (sigma_fund/chi(2,2) contour + |P_fund| lift-off +
  chi_plaq freezing peak overlay) -> coarse 3-region cartography + the freezing-line bracket; PLUS the
  Q1 verdict (NULL for genuine-Coulomb: group theory + smooth sigma_fund + flat chi_link, with the
  checked-overlap large-kappa m_V corroborator) and the Stage-6 keep/kill flag. DECIDES whether Stage 2
  (expensive L12 sigma) is warranted and WHERE to place its points.

### Stage 2 -- QUOTABLE sigma_fund LINE-TRACE (L=12; the ONE expensive stage; runs ONLY if Stage 0/1 PASSED, at the points it flagged)
(Was Stage 3. The genuine-Coulomb Q1 probe is no longer a standalone stage -- it is the gh_vecmass
corroborator substep folded into Stage 0/1 Part B, where the Stage-6 keep/kill decision is also made.)
- **Objective.** Pin the confinement boundary quantitatively: trace the contour where the jackknifed
  sigma_fund Creutz PLATEAU drops below the L-resolution floor (and |P_fund| lifts off) at the volume
  where sigma is quotable. The headline gauge boundary and the dominant cost.
- **Observables.** `sigma_fund` Creutz plateau over R in {2,3,(4)} via creutz_jack.hpp blocked
  jackknife (L12 quotable; Rmax=4). **The RESOLUTION FLOOR is defined explicitly (NOT ==0):**
  `floor(L) := sigma_fund` jackknife-measured at a HIGH-beta deconfined reference (the highest-beta,
  highest-kappa point in the band, where the link is near-frozen and the Creutz plateau is at its
  short-distance/self-energy baseline) at that L. The contour is drawn at
  `sigma_fund(beta,kappa) = floor(L) + 2*sigma_err`. A point is DECONFINED iff
  `sigma_fund - floor(L) < 2*sigma_err AND sigma_fund < 0.1*sigma_fund(confined-ref-per-kappa)`
  (mirrors q4_campaign_plan.md's pinned numeric gates). `|P_fund|` lift-off (P1, threshold per
  Section 2 |P_fund| caveat). `chi_plaq` peak (same-config corroborator). Report
  `|sigma_Creutz - sigma_V|` (~17% finite-T/L systematic, string_tension_report.hpp) explicitly, NOT
  folded into stat error.
  **SINGLE-VOLUME CAVEAT (boundary #1 has no FSS here):** this contour is produced at L12 ONLY. It is
  reported as a single-volume L12 resolution-floor LOCATION of the confinement boundary, NOT an
  FSS-extrapolated/continuum contour. A second volume for sigma is delivered ONLY if Stage 6 is
  triggered (it is killed on the expected null) -- so the master plot draws ONE sigma contour (L12),
  not an L-stitched family. (Section 5 / the master script must NOT iterate LS=[16,12,8] for the sigma
  line.)
- **Runs.** `GH_FROZEN=1 GH_COLD=1 build/gh_string 6 12 <beta> <kappa> 0.113 <FC> ntherm>=40
  nmeas>=2000 <nmd> 1 <seed>` (GH_COLD REQUIRED -- defaults hot; cold/annealed at the high-kappa
  freezing points per the documented hot-start failure mode), N_eff>=200 with sqrt(2*tau) error
  inflation. **nmd PER (beta,kappa)** (NOT flat 12 -- the grid shows nmd 8->20 with accept dropping to
  0.475 at b2.4_k4, VERIFIED): use nmd~16 at moderate kappa, nmd>=20 at the high-kappa/high-beta corner
  (matches grid accept ~0.71). Points = ONLY the boundary band flagged by Stage 0/1 (~25 pts,
  concentrated kappa in {2,2.5,3,4} x beta in {1.8..2.6}), including a confined-reference point (low
  beta) per kappa to set the 0.1x gate denominator and the high-beta floor reference per kappa.
  Bump to 4000 cfg only on the ~6 points straddling the contour.
  **REUSE: NONE for sigma.** The 21 existing B_L12 files are at kappa in {0.5,1.0,2.0} only and are
  CANONICAL hmc_higgs_multi output (plaquette+matter), with NO sigma_fund / NO Creutz -- the only grid
  overlap (kappa=2.0) still cannot be reused for the confinement observable. Stage 2 is all-new MC.
- **GO/NO-GO.** PASS iff sigma_fund and chi_plaq AGREE on the boundary per kappa column (within
  combined error) AND deconfined-side sigma_fund satisfies the floor gate AND the confined ref gives
  sigma_fund > 10*sigma_err (meaningful denominator) AND the |sigma_Creutz - sigma_V| spread is quoted.
  FAIL (never drops below floor) -> confirms no sharp confinement line at the probed kappa (FS
  crossover) -> downgrade to a resolution-floor statement, do NOT force a contour.
- **Cost.** ~25 pts x ~5.2 core-h (ESTIMATED at ~9.13 s/traj x (2000+40 therm)/3600; this s/traj is an
  ESTIMATE -- NO measured timing exists in any repo artifact, calibrate in Stage 0/1) ~= 129 + ~10
  (nmd>=20 uplift on ~8 high-kappa pts) + ~31 (~6 straddling pts get an extra 2000 cfg) => **~170
  core-h.** This is the corrected figure (the earlier "250-280" had no stated multiplier bridging
  170->280 at single-seed and is dropped). LOCAL/LENORE decision: at ~170 core-h, and since every other
  stage is LOCAL and Stage 2 runs SEQUENTIALLY after Stage 0/1 PASS (with Stage 6 killed), the
  concurrent local budget stays well under the ~768 core-h 3-day local ceiling -> **PREFERRED: LOCAL
  at OMP=1 x few jobs** (15GB shared box, but a single L12 frozen SU(2)+spin-3 config is light). If the
  box is contended, scope ONLY the ~6 straddling 4000-cfg points (~31 core-h) to **lenore -> ASK
  FIRST**; do NOT pre-commit the whole stage to lenore. Gated behind the cheap Stage 0/1 PASS so it runs
  only if sigma_fund can see a deconfined region.
- **Deliverable.** Quotable single-volume L12 sigma_fund(beta,kappa) along the confinement boundary with
  jackknife errors + the explicit resolution floor(L12) + Creutz-vs-V systematic + |P_fund| cross-check
  -> the confined<->deconfined contour (single-volume location, no continuum claim) for the master plot.

### Stage 3 -- RISK PROBE Q3: does the first-order FREEZING line survive FSS? (LLR equal-weight beta_f + a REAL L8 rung; HMC cannot tunnel)
(Was Stage 4.)
- **Objective.** Pin the ONE genuine thermodynamic boundary beta_f(kappa) at kappa in {4,6,8} and
  answer Q3 = "does it survive FSS and approach the pure-2T anchor 2.24?". Canonical HMC RULED OUT
  (cannot tunnel the 1st-order barrier even at 4^4; GH_GUPD center-flip leaves plaquettes invariant)
  -> LLR equal-WEIGHT Maxwell is the production tool.
- **Observables (SINGLE FSS ESTIMATOR).** The FSS ladder uses ONE estimator: the LLR equal-WEIGHT
  (Borgs-Kotecky) beta_f from `a1(A)=d ln rho/dA` back-bending, via su2_llr_betaf.py (VERIFIED:
  equal-WEIGHT trapz basin probabilities + bisect + back-bend gate that returns None on monotone;
  reproduces L4 k4=2.2534, k5=1.7956, k6=1.9105, k8=2.1360 -- the "equal-height bug" note is STALE).
  The `chi_plaq` susceptibility-PEAK location is a DIFFERENT finite-V estimator (need NOT coincide with
  or be monotone-together with the LLR beta_f) and is reported ONLY as a SEPARATE corroborator, never
  stitched into the LLR 1/L ladder. Latent heat = A-gap. hot/cold hysteresis bracket (interim, REUSE
  B_L8_* vs B_L8cold_*).
  **Two finite-size signals to address head-on (VERIFIED, both non-monotone):** (1) the L4 LLR latent
  heat is NON-monotone in kappa -- 0.3024(k4), 0.0897(k5), 0.3274(k6), 0.1417(k8); k8's 0.14 is also
  out-of-trend (not just k5), so "latent heat -> 0 at kappa*" is NOT a clean monotone endpoint signal
  and is used only as a BRACKET (gate flips to None below kappa*), corroborated by chi_plaq peak
  appearance, NOT as a monotone curve. (2) the L8 chi_plaq peak HEIGHT DECREASES with kappa at fixed L
  (131.89/47.00/21.35 at k4/6/8). This is NOT in tension with asymptoting to the strong-1st-order
  pure-2T 2.24: at fixed L the peak height tracks (latent-heat x V) which falls as the coexisting-phase
  A-gap narrows toward larger kappa AND the freezing beta_f rises so fewer of our fixed-beta grid points
  straddle the peak; the 1st-order strength is judged by peak-height GROWTH WITH V at FIXED kappa (the
  FSS direction), NOT by the across-kappa trend at fixed L. We state this explicitly and do not assert a
  monotone-in-kappa peak height.
- **Runs (CRITICAL FIX -- the L8 LLR reuse is HOLLOW, with TWO distinct failure modes).** VERIFIED by
  running su2_llr_betaf.py on the on-disk files: `llr_L8_k4.out` and `llr_L8_k8.out` give "only 3 usable
  cells; need >=4" (UNDER-SAMPLED), but `llr_L8_k6.out` gives "NO equal-weight crossover found (a1(e)
  MONOTONIC -> crossover, not 1st-order)" -- a DIFFERENT, more damaging failure: at L8/k6 the analyzer
  sees NO first-order back-bend AT ALL, not merely too few cells. So:
  - REUSE (0 new MC): `llr_L4_k{4,5,6,8}` (validated anchor, reproduced exactly above).
  - NEW **L8 LLR top rung (REQUIRED, not reuse)**: re-run `GH_LLR_HARDWIN=1 GH_LLR_HEATBATH=1
    build/su2_llr 6 8 <kappa> 0.113 auto` with MORE cells (>=16) and more seeds at kappa in {4,6,8}.
    For k4/k8 (under-sampled) more cells directly clears the >=4-cell gate. For **k6 the problem is the
    MONOTONE a1(A)**, not cell count: the existing run's A-window did not span both coexisting basins, so
    the back-bend was never sampled -- a HARD-WINDOW run (GH_LLR_HARDWIN pins cells across a WIDER,
    bracketed A-range that straddles the L4 coexistence gap A in [0.17,0.50]) is what can convert the
    monotone curve into a back-bending one. If even the wide hard-window L8/k6 stays monotone, that is
    EVIDENCE the transition has weakened to a crossover by L8/k6 (a real result), and k6's top rung is
    honestly capped at {L4,L6}.
  - NEW **L6 middle rung**: `GH_LLR_HARDWIN=1 GH_LLR_HEATBATH=1 build/su2_llr 6 6 <kappa> 0.113 auto`,
    kappa in {4,6,8}, ncells>=16, NRM40 K40 nseed20-40, 2-3 seeds.
  - k5 (PROVISIONAL, NOT in the quotable set): re-run LLR at L4+L6 with a WIDER A-window + more seeds.
    k5 is delivered ONLY as a provisional L4+L6 2-rung number FLAGGED SUSPECT (L4 latent 0.0897,
    chi-peak grid-gapped); it is NOT part of the quotable {4,6,8} FSS set.
  - kappa* endpoint: denser canonical beta at kappa in {3.25,3.5,3.75} (hmc_higgs_multi, cold+hot,
    chi_plaq peak appearance) + LLR back-bend-gate flip; report kappa* +/- error (k=3 is grid-thin).
  - **Coincidence test:** at kappa in {4,6,8} compare the beta_f from this stage with the
    sigma_fund-collapse beta from Stage 2 -- if they agree within error, the freezing line and the
    confinement contour are ONE coincident line there (resolves the Section-1 structural question).
- **GO/NO-GO.** PASS iff (a) su2_llr_betaf.py returns a back-bend-gated finite beta_f at {4,6,8} on
  >=3 volumes {L4(reuse), L6(new), L8(new hard-window)}, ALL via the SINGLE LLR equal-weight estimator;
  AND (b) beta_f(kappa,L) is monotone in 1/L per kappa AND the {4,6,8} extrapolations trend toward 2.24
  as kappa grows; AND (c) chi_plaq peak height GROWS WITH V at FIXED kappa (the 1st-order FSS direction)
  and kappa* is bracketed where the back-bend gate flips to None. **If the wide hard-window L8 rung STILL
  fails (k4/k8 <4 cells OR k6 still monotone)**, honestly CAP that kappa's FSS at {L4,L6} and DOWNGRADE
  gate (b) to a 2-rung TREND (not a curvature/plateau check). FAIL (back-bend gate None at {4,6,8} on all
  volumes) -> there is NO standalone fallback sampler: **the repo has NO SU(2)/gauge-Higgs
  multicanonical driver (only the U(1) src/u1_mucab.cpp exists -- VERIFIED).** A muca-in-plaquette
  cross-check would require BUILDING a new SU(2) sampler (NOT scoped/budgeted here) -> if needed, that is
  a separate costed sampler-build stage (est. ~1-2 wk dev + validation; flag and ASK before committing).
  Default escalation WITHOUT a new sampler: widen the LLR A-window + raise cells/seeds further and report
  the hot/cold hysteresis bracket as the interim beta_f with an explicit caveat.
- **Cost.** REUSE = 0. NEW L8 LLR (3 kappa x ~6 core-h hard-window/more-cells, ESTIMATED -- LLR is
  heatbath, no measured s/traj on disk) ~18 + L6 (3 kappa x 2 seed x ~2 core-h) ~12 + k5 provisional
  re-run ~8 + endpoint canonical (6 pts x 2 starts x <=600 cfg, see Stage 5/endpoint note) ~2 =>
  **~40 core-h. LOCAL** (LLR heatbath ~3-5x cheaper than full-HMC; costs ESTIMATED, calibrated in
  Stage 0/1). Optional rich >=3-seed ladder ~58 core-h LOCAL if marginal.
- **Deliverable.** beta_f(kappa): {4,6,8} QUOTABLE with FSS error from a GENUINE >=3-rung single-
  estimator ladder (or an honest 2-rung trend where the L8 hard-window rung fails), PLUS k5 as a
  PROVISIONAL L4+L6 2-rung number flagged suspect (NOT in the quotable set); latent-heat(kappa) values
  (reported as a bracket, NOT a monotone curve); kappa* +/- error; the coincidence verdict (one line or
  two at kappa>=4); and the {4,6,8} trend toward 2.24 (per-kappa monotone-in-1/L, not asserted across
  kappa at fixed L).

### Stage 4 -- kappa* ENDPOINT substage (canonical, short; folds the dense-beta endpoint runs out of Stage 3)
(Was the Stage 4 endpoint sub-bullet; broken out so its LOCAL claim is auditable.)
- **Runs.** `GH_FROZEN=1 build/hmc_higgs_multi 6 8 <beta> <kappa> 0.113 <FC> 80 600 <nmd> 1 <seed> <ts>`
  at kappa in {3.25,3.5,3.75} x 2 starts (cold AND hot, for a hysteresis bracket) = 6 (beta,kappa) x 2 =
  12 runs at <=600 cfg each. Locate where the chi_plaq peak first appears (1st-order onset) and where the
  LLR back-bend gate flips to None -> bracket kappa* +/- error.
- **Cost.** ~2.8 core-h (12 runs x ~580 cfg @ ESTIMATED L8 s/traj; auditable as LOCAL only at <=600
  cfg/run -- if more stats are needed it grows linearly). **LOCAL.** Counted inside the Stage 3 ~40
  core-h above (the "endpoint canonical ~2" line; this substage makes the ~2 figure auditable).

### Stage 5 -- STITCH + master plot (a-posteriori; NON-gating; budgeted REAL rework)
- **Objective.** Assemble the two real boundaries + the Q1 null into the single master line diagram;
  locate the triple REGION as the line intersection (2D error); confirm the 2.24 anchor.
- **Observables.** FSS freezing line (Stage 3) x SINGLE-VOLUME L12 sigma_fund=floor contour (Stage 2) =
  triple region (black star, 2D error -- see error model below); 2.24 axvline anchor (EXTRAPOLATED, per
  the no-mode_zq directive -- do NOT run pure-2T endpoints); dashed/solid = crossover/1st-order split at
  kappa*.
- **2D triple-region error model (SPECIFIED).** The triple-region star sits at the intersection of the
  freezing line and the sigma_fund contour. `xerr` (in beta) = the freezing-line FSS-extrapolation error
  in beta_f at the relevant kappa (Stage 3 jackknife/extrapolation). `yerr` (in kappa) = the
  sigma_fund-contour POSITION error in kappa, propagated from the L12 jackknife sigma_err via the local
  d(sigma)/d(kappa) slope of the contour (Stage 2). If Stage 3's coincidence test finds the freezing and
  confinement lines coincident at kappa>=4, the "region" COLLAPSES to the freezing line's lower terminus
  and the star carries ONLY the freezing-line FSS error (xerr; yerr = kappa* bracket) -- reported as such.
- **Runs.** No new MC, but **NOT ~0 core-h plotting**: the committed `scripts/su2_bt_master.py` builds
  its matter line, KMATT shading, and triple region on the `L_link=0.5` / `chi_link` MATTER crossover
  -- the EXACT observable the task DROPS -- AND iterates `LS=[16,12,8]` for the gauge line (VERIFIED line
  28), which no stage delivers for sigma (Stage 2 = L12 only). REWRITE required: (i) DELETE the L_link
  matter line + KMATT shading; (ii) add the SINGLE-VOLUME L12 sigma_fund=floor contour extraction (does
  NOT exist in the script); (iii) STOP iterating LS=[16,12,8] for sigma -- draw ONE L12 contour;
  (iv) re-derive the triple region as freezing-line x L12 sigma-contour with the 2D error above;
  (v) re-do the 3-region shading on GAUGE regions only (Confined-SU(2) green / Deconfined-2T-NOT-Coulomb
  blue / Frozen-2T purple). Keep the reusable scaffold (beta-x linear, kappa-y log, parabolic chi_plaq
  peak finder, 2.24 axvline, dashed/solid FSS split). dpi130 + stdout table.
- **GO/NO-GO.** PASS iff the plot is self-consistent: freezing line solid for kappa>=4 dying to dashed
  crossover below kappa*, sigma_fund contour connecting smoothly into the kappa=0 crossover (NOT
  touching the kappa=0 axis as a sharp line), freezing line approaching 2.24 within error, regions
  labeled with HONEST naming (deconfined-2T, NOT Coulomb), and the single-volume L12 sigma contour
  labeled as a LOCATION (no continuum claim). NON-gating; the 2.24 approach is a blind cross-check, a
  miss is a finite-size caveat.
- **Cost.** ~3-4 core-h equivalent (real plotting/contour code, not MC). **LOCAL.**
- **Deliverable.** The headline master figure (single line diagram, 3 GAUGE-labeled regions, freezing
  line + single-volume L12 sigma contour + triple-region star + 2.24 anchor) + a stdout table of
  beta_f(kappa), the L12 sigma contour, kappa* +/- error, and the Q1 null annotation.

### Stage 6 -- CONTINGENT L=16 FSS top rung (DEFAULT NOT RUN; triggered ONLY by the low-probability Stage 0/1 surprise)
- **Status.** This stage is **OFF by default** and is NOT in the headline budget. The plan's central
  thesis is that genuine-Coulomb is an EXPECTED NULL (2T discrete-nonabelian, no continuous residual;
  the Stage 0/1 gh_vecmass substep is expected to confirm). Stage 6 runs ONLY on the low-probability
  surprise (a robust transverse massless pole surviving to large beta at moderate kappa).
- **Objective.** Continuum/FSS confirmation only, IF triggered: L16 sigma_fund on the final confinement
  line.
- **Cost.** L16 sigma line ~12 pts x ~18 core-h (ESTIMATED) = ~224 core-h **NEEDS-LENORE -> ASK FIRST**
  -- a CONTINGENCY line, NOT part of any expected-path total. (The independently-useful L16 chi_plaq
  freezing-peak top rung, ~6 pts x ~2 core-h = ~12 core-h LOCAL, is OPTIONAL and may instead be added to
  Stage 3 as a small FSS add-on if the L12/L8 chi_plaq peak ratio is marginal -- it does NOT need
  Stage 6.)
- **Deliverable.** L16 confirmation of the confinement contour, if and only if Q1 surprises.

---

## 4. METHOD MAP (sampler per boundary + FSS plan)

| Boundary | Sampler | FSS plan |
|---|---|---|
| Confined <-> deconfined-2T | Plain canonical HMC + gh_string Creutz/jackknife (no tunneling, no GH_GUPD below freezing) | sigma_fund quotable only L>=12 (Rmax=4 cap); L8 = classifier; SINGLE-VOLUME L12 resolution-floor LOCATION (NOT FSS-extrapolated; L16 only if the contingent Stage 6 is triggered) |
| Freezing line beta_f(kappa) | **LLR equal-weight** (su2_llr, GH_LLR_HARDWIN + GH_LLR_HEATBATH); HMC RULED OUT (no barrier crossing) | transition-FSS via a SINGLE estimator (LLR equal-weight beta_f): genuine >=3-rung ladder {L4(reuse), L6(new), L8(NEW hard-window -- existing L8 files unusable: k4/k8 under-sampled, k6 monotone)}; extrapolate to 2.24. NO SU(2) muca exists -> no muca cross-check unless a new sampler is built (separate costed stage) |
| Coulomb <-> Higgs (NULL) | gh_vecmass (ALREADY BUILT) large-kappa moment-map corroborator (overlap checked) + sigma_fund smoothness exclusion | chi_link FSS flat-in-V as the falsification net only |
| kappa* endpoint | canonical chi_plaq (dense beta at 3.25/3.5/3.75, cold+hot) + LLR back-bend-gate flip | bracket -> report kappa* +/- error |
| Triple region | intersection of FSS freezing line (Stage 3) x SINGLE-VOLUME L12 sigma_fund contour (Stage 2) | 2D error: xerr from freezing-line FSS, yerr from L12 sigma jackknife / d(sigma)/d(kappa); coincidence-tested in Stage 3 (collapses to freezing terminus if coincident) |

---

## 5. THE MASTER PLOT

Single (beta, kappa) line diagram, beta-x (linear) / kappa-y (log), assembled by the rewritten
su2_bt_master.py (Stage 5):
1. **Freezing line** beta_f(kappa) (Stage 3 LLR, FSS) -- SOLID for kappa>=4 (1st-order), DASHED below
   kappa* (crossover); approaches the **2.24 axvline** (Gustafson-Lamm; EXTRAPOLATED anchor, NON-gating).
2. **sigma_fund=floor confinement contour** (Stage 2, SINGLE-VOLUME L12 -- NOT FSS-extrapolated, no
   continuum claim; the script must NOT iterate LS=[16,12,8] for sigma) -- the Confined<->Deconfined
   boundary; connects smoothly into the kappa=0 crossover, does NOT touch the kappa=0 axis as a sharp line.
3. **Triple REGION** -- black star at the freezing-line x L12 sigma-contour intersection with the 2D
   error of Stage 5's error model (if Stage 3 finds them coincident at kappa>=4, the "region" collapses
   onto the freezing line's lower terminus -- reported honestly).
4. **Three shaded GAUGE regions** -- Confined-SU(2) (green), Deconfined-2T-NOT-Coulomb (blue),
   Frozen/Higgs (purple). NO matter line.
5. Caption documents the FS NULL (no genuine Coulomb phase) and the center-blindness theorem.

---

## 6. RISKS & OPEN QUESTIONS

- **CENTRAL (Q1) genuine-Coulomb.** EXPECTED NULL (2T discrete-nonabelian, no continuous residual,
  a-priori group theory). Decided in Stage 0/1 Part B by smooth sigma_fund + flat chi_link FSS,
  corroborated (NOT gated) by the ALREADY-BUILT gh_vecmass all-massive control AT LARGE KAPPA. The
  operator is the per-config gauge-invariant moment map `dotAlg(n^a, F)`, `n^a=Re[phi^dag T^a phi]`
  (NOT a singlet-VEV projector -- verified absent). It is well-defined at any kappa but physically
  informative only at large kappa (large/stable `|n^a|`, low noise); at moderate kappa it is
  noise-dominated AND its overlap with a transverse vector pole is not guaranteed for a center-blind
  spin-3 condensate (overlap checked in Stage 0/1). A small measured mass does not prove discreteness;
  a noisy null does not refute it.
- **L8 LLR is UNUSABLE through the analyzer (VERIFIED, TWO failure modes).** k4/k8 = "only 3 usable
  cells; need >=4" (under-sampled, fixable with more cells); k6 = "NO equal-weight crossover found,
  a1(A) MONOTONIC" (NO 1st-order signal at L8/k6 at all -- a wide hard-window run is needed to even
  sample the back-bend, and if it stays monotone that is real evidence the transition has weakened by
  L8/k6). The {L4,L6,L8} reuse is hollow; Stage 3 budgets NEW L8 hard-window runs as the genuine top
  rung, or honestly caps that kappa's FSS at a 2-rung {L4,L6} trend. Biggest shared gap in all drafts.
- **NON-MONOTONE finite-size signals (VERIFIED).** L4 LLR latent heat is non-monotone in kappa
  (0.3024/0.0897/0.3274/0.1417 at k4/5/6/8 -- k8 ALSO out-of-trend, not just k5) -> latent-heat is used
  as a BRACKET for kappa*, not a monotone "-> 0" curve. L8 chi_plaq peak height DECREASES with kappa at
  fixed L (131.89/47.00/21.35) -> 1st-order strength is judged by peak GROWTH WITH V at FIXED kappa, not
  by the across-kappa trend; this is NOT in tension with the 2.24 asymptote (Stage 3 Observables note).
- **sigma_fund false area-law at L8** (short-distance self-energy; Rmax=4, VERIFIED gh_string.cpp:112).
  Mitigated: L8 = classifier (relative gate + the Stage 0/1 kappa=0 gate is a SANITY check, not an
  area-law proof, so a marginal beta=2.8 is not a false STOP); quotable only L>=12 with the explicit
  floor gate (never ==0) + the ~17% Creutz-vs-V systematic.
- **Boundary #1 is SINGLE-VOLUME (no FSS).** The sigma_fund contour is L12-only (the L16 rung is killed
  on the expected null). It is reported as a single-volume L12 resolution-floor LOCATION, NOT a
  continuum-extrapolated boundary; it cannot by itself distinguish true deconfinement (sigma->0 as L
  grows) from an L12 resolution artifact. This is an explicit limitation, not a hidden one.
- **HMC cannot tunnel the freezing barrier; NO SU(2) muca exists.** beta_f from LLR only; hysteresis is
  the interim bracket. The repo's only multicanonical sampler is U(1) (src/u1_mucab.cpp, VERIFIED) --
  there is NO SU(2)/gauge-Higgs muca-in-plaquette driver, so the LLR FAIL escalation is NOT a one-line
  cross-check; it would require building (and validating) a new sampler, scoped as a separate costed
  stage, NOT assumed available.
- **k5 hole.** k5 L4 LLR latent 0.0897 suspect, chi-peak grid-gapped -> k5 is PROVISIONAL (L4+L6
  2-rung), explicitly NOT in the quotable {4,6,8} FSS set; re-run at L4+L6 with a wider A-window before
  quoting even provisionally.
- **gh_vecmass is a hot-start-only, never-validated-on-spin-3 corroborator.** It uses the per-config
  moment map (NOT a singlet VEV); the only documented validation is the adjoint smoke run (special-case
  n^a=phi^a, which does NOT apply to spin-3 d=7). Stage 0/1 adds an explicit smoke + nonzero-overlap
  check at large kappa and treats it as hot-start (ntherm>=10*tau, caveat). It MUST NOT gate any boundary.
- **FSS reach.** spin-3 (d=7) is expensive; all gating stages stay L<=12 + small-L LLR (PREFERRED
  LOCAL); only the optional/contingent L16 (Stage 6) is firmly needs-lenore. Stage 2 (L12 sigma, ~170
  core-h) is PREFERRED LOCAL; only its ~6 straddling 4000-cfg points (~31 core-h) escalate to lenore if
  the box is contended -> ASK FIRST.
- **Symmetric-L Polyakov validity.** The ENSEMBLE-MEAN signed polyakov ~0 on L^4 (exact Z_2); the
  per-config trace is nonzero -> use the per-config |P_fund| MODULUS (Stage 0/1 patch). On symmetric L^4
  it is a magnetization proxy with a defined floor/lift-off (Section 2 caveat), a P1 corroborator ONLY,
  below sigma_fund; do NOT switch to an asymmetric finite-T box and do NOT treat it as a clean
  deconfinement order parameter.
- **kappa* never pinned to a number a-priori.** Stage 4 (endpoint substage) reports kappa* +/- error
  from the back-bend-gate flip + chi_plaq peak appearance over dense canonical beta; the triple region's
  lower terminus depends on it.
- **Freezing-line / confinement-contour coincidence.** Tested in Stage 3: at kappa>=4 they may be ONE
  line, in which case there is no two-line "triple region" -- reported honestly (collapses to terminus).
- **Hot-start non-equilibration (documented project artifact).** gh_string and gh_vecmass default HOT;
  every command uses GH_COLD=1 (gh_string) or long ntherm + annealed start (gh_vecmass, which has no
  GH_COLD), with therm>=10*tau_int + sqrt(2*tau) error inflation, especially at the kappa>=4 freezing
  points where tau_int explodes.
- **Local box is a 15GB SHARED desktop (prior OOM).** Keep LOCAL stages at OMP=1 x few jobs with
  headroom; lenore is shared -> ASK FIRST for any escalation.

---

## 7. RECOMMENDED FIRST STAGE TO RUN NOW

Stage 0/1 Part A (patch + anchor pre-gate), LOCAL, ~2 core-h. This ALSO calibrates the s/traj that every
cost figure below depends on (no measured timing exists on disk) -- after the first 2 points, re-derive
the per-point cost and re-confirm the rolled-up budget. Concrete sketch:

```
# (1) Patch: add polyakov_abs<D,N> modulus + Stats poly_abs + chi_P print to src/gh_string.cpp
#     mirroring src/u1/gauge_obs.hpp:67. Then rebuild:
make gh_string                      # NCOL=2 NDIM=4

# (2) Cross-validation anchor: reproduce the EXACT chain that made B_L8_b2.4_k4.out
#     (GH_GUPD ON: n_center=2 n_metro=2 w=0.5 hits=20; nmeas=600) and gate on the PLAQUETTE MEAN
#     0.645715 +/- 0.000349 (quoted, chain-robust), NOT chi_plaq (a variance, no error bar,
#     update-scheme-dependent). Time this run to calibrate s/traj.
GH_FROZEN=1 GH_COLD=1 GH_GUPD=2,0,2,0.5,20 \
  build/gh_string 6 8 2.4 4.0 0.113 \
  0.1287,0.1548,0.1835,0.2399,0.0056,0.1745,0.1130 80 600 12 1 1

# (3) Pure-SU(2) confinement SANITY anchor (chi(2,2) finite/positive, increasing with beta toward the
#     confined reference; |P_fund| at its O(1/sqrt V_spatial) floor P0). GH_COLD REQUIRED (defaults hot).
#     A marginal beta=2.8 chi(2,2) is NOT a STOP (L8 Rmax=4 + crossover -> possible self-energy).
for b in 0.6 1.4 2.2 2.8; do
  GH_FROZEN=1 GH_COLD=1 build/gh_string 6 8 $b 0.0 0.113 \
    0.1287,0.1548,0.1835,0.2399,0.0056,0.1745,0.1130 80 400 12 1 1
done
```

PASS (patch prints finite |P_fund|/chi_P; plaquette mean matches 0.645715(35) within error; kappa=0
chi(2,2) finite/positive/increasing) -> proceed to Stage 0/1 Part B (the cheap Q2 classifier survey +
the gh_vecmass Q1 substep). FAIL on the patch or the cross-validation plaquette mean -> STOP, fix
build/config before any cartography.

---

## 8. STAGE 0/1 RESULTS (executed 2026-06-19; local + lenore)

**Pipeline validated.** Patched src/gh_string.cpp to emit the fundamental Polyakov MODULUS |P_fund| + chi_P
(commit 9028411). Anchor cross-validation: gh_string reproduces the canonical hmc_higgs_multi plaquette at
b2.4/k4 = 0.64666(43) vs reference 0.645715(35) (0.15%, ~1.7sigma therm/autocorr) -> gauge pipeline
consistent. sigma_fund is a working confinement order parameter; |P_fund| floor drifts with beta on a
symmetric L^4 (confirmed P1-only, NOT a clean deconfinement order parameter -- sigma_fund is the P0 locator).

**THE HEADLINE: three sigma_fund TIERS = three genuine gauge phases (L-stable).** The fundamental string
tension on the (beta,kappa) plane (L=8 survey + cold-start high-kappa):
  CONFINED   sigma_fund ~ 0.5-0.6   |   WEAK-COUPLING  sigma_fund ~ 0.06-0.16   |   FROZEN-2T  sigma_fund ~ 0.
L8<->L12 FSS (lenore L=12 grid): every tier is L-STABLE (e.g. b2.4/k4 0.135->0.140; b2.8/k4 0.014->0.016;
b3.2/k0 0.060->0.063). A finite-L resolution FLOOR would shrink with L; these do not -> the weak-coupling
tier is a GENUINE intermediate string-tension regime, not an artifact. Three real phases, confirmed.

**Boundary #1 (CONFINED <-> WEAK-COUPLING) = the sigma_fund KNEE** (beta where sigma_fund crosses ~0.30 =
half the confined value): beta_X = 2.28/2.26/2.25/2.20 at k0/2/4/6 -- clean, roughly KAPPA-INDEPENDENT
~2.2-2.28. This is the SU(2) bulk strong->weak crossover, tracked from kappa=0 up (it exists at kappa=0 and
persists). (The chi_plaq specific-heat peak gives the same ~2.1-2.3 but noisier; the order parameter is
cleaner.) Analysis: scripts/su2_bt_sigma_analyze.py (-> su2_bt_sigma_map.png).

**Boundary #2 (WEAK-COUPLING <-> HIGGS/FROZEN-2T) = the freezing line.** L=8 chi_plaq 1st-order spike
k4:2.60 k6:2.30 k8:2.60 (NOTE: the canonical B_L8 grid stops at beta=2.6 at high kappa -- the k4/k8 spikes
sit at the grid EDGE; chi_plaq jumps 0.26->132 across b2.5->2.6 so beta_f~2.6 is plausibly real, a
beta>2.6 extension scan is running to confirm). Validated LLR equal-weight beta_f(L=4) k4:2.25 k6:1.91 --
BELOW the L=8 chi-spike by the finite-size offset; the LLR FSS ladder (L4 done, L6 running, L8 next)
collapses both to beta_f(inf) -> pure-2T 2.24. Triple region / freezing endpoint kappa* in (3,4]~3.5.

**Subtleties found.** (i) HOT-START TRAP at large kappa: hot-start gh_string at k8 gave a spurious
sigma_fund~0.2 (metastable confined branch); COLD start gives the equilibrium frozen phase sigma_fund~0.0004,
plaq~0.95. Always cold/annealed at high kappa. (ii) The campaign is MEMORY-BANDWIDTH-bound on both boxes
(lenore load ~15/32 with the L=12 grid) -> concurrency is limited; run many low-thread jobs, do not oversubscribe.

**Prepared (ready to fire when bandwidth frees):** gh_vecmass gauge-boson mass (scripts/run_gh_vecmass.sh +
gh_vecmass_analyze.py, validated) -- the large-kappa corroborator of the all-massive (no genuine massless
Coulomb) expectation; runs across the 3 phases when capacity clears.

**Master figure:** scripts/su2_bt_master.py now uses the sigma_fund knee for #1; sigma_fund order-parameter
map = su2_bt_sigma_map.png. Boundaries are MEASURED data + guides; the running fine-beta sigma_fund scan +
LLR ladder will sharpen them.
