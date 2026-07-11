# SU(2)→2T Emergence Identification Program

**Scope.** Establish, without ever simulating a pure-2T / κ=∞ / mode_zq anchor, that the
κ→∞ limit of the frozen spin-3 ({6}, d=7) Higgs phase of 4D SU(2) gauge–Higgs is the
pure binary-tetrahedral (2T = SL(2,3), |G|=24) gauge theory. All comparisons are to
**group theory** (computed read-only from `src/rep/finite_subgroups.hpp` `gens_2T` via
`close_group`) and to the **literature** freezing value β_f(2T)=2.24(8)
(Gustafson–Lamm–Lovelace, arXiv:2208.12309; companions 2O=3.26 arXiv:2312.10285, 2I=5.82).

This document is the vetted, ranked synthesis of a full adversarial design pass. The
adopted battery is the top-ranked *cheapest-decisive* program grafted with the two
decisive moves of the *dynamics-first* program (the β_f degeneracy demotion, and the
no-continuous-residual leg).

---

## 1. The claim and the logical structure of a no-anchor proof

### 1.1 What must be proven

"κ→∞ realizes pure-2T gauge theory" is a **conjunction of two independent claims**, and
neither implies the other:

- **IDENTITY.** The residual gauge little group is the *full* group 2T — not a subgroup
  (Q8, Z6, Z4, Z3, Z2), not a supergroup reached by over-freezing (2O, 2I), not the
  same-trace-multiset dicyclic twin Q12 = Dic3, not a surviving continuous residual
  (U(1)), not "unbroken/weak-coupling SU(2)."
- **DYNAMICS.** The κ→∞ gauge sector undergoes a genuine **first-order bulk freezing**
  (finite latent heat, interface barrier growing with volume) whose coupling extrapolates
  to the 2T literature value 2.24(8) and *not* to 2O=3.26 or 2I=5.82.

A pure-2T anchor run would settle both at once by construction; it is **forbidden** (it
biases the numerics and is disallowed by directive). We replace it with finite-κ
extrapolation compared to analytic fingerprints. The price of dropping the anchor is that
no single observable is decisive, so decisiveness must come from a **battery of
mechanistically independent legs** whose *different* failure modes make their agreement a
genuine triangulation rather than one extrapolation read several times.

### 1.2 Why the freezing value alone is NOT a group proof (the load-bearing caveat)

β_f→2.24 is **numerically degenerate** with two impostors that carry no 2T structure:

1. the generic pure-SU(2) strong→weak **bulk crossover** at β≈2.15 (our χ_plaq
   specific-heat peak; kappa-independent, FSS-confirmed, no latent heat), and
2. a **Bhanot–Creutz induced-adjoint** first-order line at β≈2.2. The spin-3 Higgs is
   integer = N-ality-0 = center-blind; integrating out its frozen fluctuations generates
   center-even (adjoint + higher-even-triality) plaquette terms, and the SU(2)
   fundamental–adjoint plane has a genuine first-order transition whose fundamental-axis
   location sits ≈2.1–2.3 — on top of 2.24, and genuinely first-order.

**Consequence (adopted from the dynamics-first program).** The freezing leg (F7/S4) is
**demoted**: it proves "a genuine matter-blind first-order discrete freezing near 2.24"
and it *excludes 2O/2I by value*, but it can NOT separate emergent-2T from adjoint-frozen
SU(2). Every group-identification claim is therefore carried by the static half-trace
fingerprint (F1/F2), its multiplicity/character refinement (A1b/F4), and the orthogonal
D=3 screening certificate (F3). β_f is a 2O/2I-exclusion plus a consistency anchor, never
a standalone 2T proof.

### 1.3 Why matter-blind observables are MANDATORY here

By Elitzur no gauge-variant / φ-dressed operator can serve as an order parameter, and by
Fradkin–Shenker the Higgs and confined regions are analytically connected — the Higgs
phase has **no local gauge order parameter**. The spin-3 condensate is N-ality-0, so it
**cannot screen the SU(2) center Z2** (the half-integer Wilson/Polyakov loops stay good
order parameters at all κ). Two design rules follow and are enforced throughout:

- **Use closed, gauge-invariant loops.** The per-plaquette half-trace x=½Re Tr U_pl is
  gauge-invariant (gauge factors telescope) and φ-independent → exactly matter-blind and
  needs no gauge fixing. The single-*link* half-trace is gauge-variant (fills the coset
  continuum) and is used only as a gauge-fixed corroborator, never as a decision variable.
- **Read the GAUGE sector, not the matter sector.** ⟨cos⟩_link / χ_link / L_link are a
  center-blind crossover, not the Higgs order parameter (Fradkin–Shenker). The transition
  we locate is a gauge Z2 order/disorder (certified matter-blind by |P_½| decoupling from
  L_link), not matter ordering.

---

## 2. The 2T group-theory target sheet (fingerprints in lieu of a pure-2T run)

All numbers **VERIFIED** by `close_group(gens_2T)` = 24 elements, all det=+1 unitary.
Generators g_i=diag(i,−i), g_T=½[[1+i,1+i],[−1+i,1−i]].

**(a) Fundamental half-trace multiset (½Tr = ½Re Tr).**

| ½Tr | −1 | −½ | 0 | +½ | +1 |
|---|---|---|---|---|---|
| mult (Haar) | 1 | 8 | 6 | 8 | 1 |
| norm | .0417 | .3333 | .25 | .3333 | .0417 |

Support = exactly **{−1,−½,0,+½,+1}** (5 lines). Products of 2T elements close in 2T →
plaquettes and any rectangular loop populate ONLY these five values.

**(b) Seven conjugacy classes** sizes {1,1,6,4,4,4,4}=24 with (size,½Tr,order):
C1(1,+1,1); C₋₁(1,−1,2)=−I; C4(6,0,4)=the six Q8\{±I}=±iσ_k; C3a(4,+½,6), C3b(4,+½,6);
C2a(4,−½,3), C2b(4,−½,3). ½Tr merges the 7 classes into **5** trace values
(C3a/C3b degenerate at +½, C2a/C2b at −½) — trace alone can never split these.

**(c) Seven irreps** dims **(1,1,1,2,2,2,3)**, Σd²=24. A0(triv), A1, A2 [the two
ω=e^{2πi/3}-valued Z3 = 2T/Q8 characters], E′(2)=spin-½, 2b(2), 2c(2), T(3)=spin-1.

**(d) Spin subduction j→2T** (A0-content = screening rule):
j=0→A0; ½→E′; 1→T; 3/2→2b+2c; **2→A1+A2+T (NO A0)**; 5/2→E′+2b+2c;
**3→A0+2·T (CONTAINS A0)**; 7/2→2E′+2b+2c; 4→A0+A1+A2+2T.
→ **screened set {0,3,4,…}**, H-charged {½,1,3/2,2,5/2,7/2}; **j′=3 is the lowest
nontrivial screened probe.**

**(e) Subgroup chain** 2T(24) ⊃ Q8(8) ⊃ Z2(2) ⊃ 1; 2T/Q8=Z3, Q8/Z2=V4, Z2={±I}=SU(2)
center. Center charge (−1)^{2j}: half-integer Z2-odd (center order params), integer
Z2-blind.

**(f) Discriminator half-trace supports (all VERIFIED by close_group):**

| group | \|G\| | half-trace support beyond {±1,0} | separator from 2T |
|---|---|---|---|
| **Q8** | 8 | none (support {−1,0,+1}, mult {1,6,1}) | **±½ present in 2T, absent in Q8** |
| **2T** | 24 | ±½ | — |
| **Dic3=Q12** | 12 | ±½ (support identical to 2T!) | **multiplicity {1,2,6,2,1}, \|G\|=12 vs 24** (weights, not support) |
| **Dic6** | 24 | ±½, **±0.866** | **±0.866 line** |
| **2O** | 48 | ±½, **±0.7071=±1/√2** | **±0.7071 line** |
| **2I** | 120 | ±½, **±0.309, ±0.809** | **±0.309/±0.809 lines** |

**Screening discriminators (D=3, VERIFIED):** 2T = (σ₂>0, σ₃→0); **Q8 also screens j′=2**
(σ₂→0); **2O screens neither** j′=2 nor j′=3 (first screened = j′=4). The ordered pair
(σ₂>0 ∧ σ₃→0) is 2T-unique among {Q8,2T,2O}.

**Freezing anchor (literature only):** β_f(2T)=2.24(8); 2O=3.26; 2I=5.82. First-order bulk
freezing (frozen ordered phase, not Coulomb — a finite group has no continuum limit).

---

## 3. The vetted observable battery

Notation per leg: **MB** = matter-blind, **GI** = gauge-invariant, **κ→∞** =
extrapolation, **target**, **rule**, **artifact** = the artifact that fools it,
**feasibility/build**, **cost**, **verdict** (survives adversarial verification / what it
separates). Every leg here **survived** adversarial review, several *with-fix*; the fixes
are folded in. Group targets independently reproduced by `close_group`.

### F1/F2 — gauge-invariant per-plaquette half-trace histogram ρ(x) — GROUP IDENTITY (support)
- **Def.** x=½Re Tr U_pl over all L⁴·6 plaquettes × frozen-phase configs; 200–401 fine
  bins on [−1,1] (bin centers pinned on {0,±½,±1}; forbidden points 0.7071/0.309/0.809/
  0.866 fall strictly between centers). **MB yes** (no φ). **GI yes** (closed loop, no
  gauge fixing). Derived: support S; off-lattice weight w_gap(κ)=mass >δ=0.05 from the 5
  lines; spike width σ_spike; forbidden-bin masses.
- **κ→∞.** *Positions* κ-independent (baked in: at κ=∞ each link ∈ Stab(φ)=2T so U_pl∈2T
  exactly at any β/L/gauge). The empirical content is *sharpening*: fit **w_gap and
  σ_spike vs 1/κ (or erfc/exp in √κ)** → 0. **Fix (folded):** do NOT fit σ_spike vs 1/L
  — at κ=∞ the width is L-independent (per-link coset RMS ~1/√κ, local); the L-ladder is a
  spike-POSITION-stability + statistics check only.
- **Target.** Support = {−1,−½,0,+½,+1}; Q8/2O/2I/Dic6 as in §2(f); continuous SU(2) =
  Haar semicircle √(1−x²).
- **Rule.** CONFIRM support: ±½ present >5σ (¬Q8), no ±0.7071 (¬2O), no ±0.309/±0.809
  (¬2I), no ±0.866 (¬Dic6), w_gap→0 (¬continuum). **Fix:** define w_gap model-agnostically
  as weight outside δ of the *union* of candidate supports; use a **forward-model
  full-shape χ²** (self-calibrate the broadening kernel from the isolated +1 peak, convolve
  each candidate delta-multiset, compare full shapes) rather than a seeded 5-Gaussian fit
  — a 2T-broadened shape differs from a Q8-broadened one in shoulder mass even when the eye
  sees no separate ±½ peak.
- **Artifact.** (i) Finite-κ continuum broadening mimics partial freezing → require
  monotone w_gap,σ_spike shrink over the κ-ladder. (ii) **Z2 center symmetry** forces
  ρ(x)=ρ(−x) *in POSITIONS* (½Tr(−U)=−½Tr) — use as a symmetry-of-support check;
  **do NOT** impose ±½/∓½ weight equality (Boltzmann-tilted, see below). (iii)
  Occupancy: deep-frozen ordered branch collapses toward +1, depleting the discriminating
  ±½/0/−1 lines → read just above β_f (disordered-but-2T-localized), not at β≫β_f.
- **Feasibility/build.** No SU(2) config I/O exists anywhere (only U(1) LLR), so this is a
  fresh re-run with a **new accumulator** (`accumulate_plaq_halftrace` in a new
  `src/measure/*.hpp`, ~40 lines reusing the `avg_plaquette` loop) dumped via a new
  `GH_DUMP_PLAQHIST` env hook mirroring the existing `GH_DUMP_LLINK` block (default
  behavior byte-unchanged). <5% wall overhead.
- **Cost.** ~20–35 core-h standalone (κ{4,6,8,12}, L{6,8} local, L12 lenore); ≈0 marginal
  if it rides the F7/S4 freezing runs.
- **Verdict.** SURVIVES (yes-with-fix). Separates 2T from generic-frozen, **Q8, 2O, 2I,
  Dic6** by support; **cannot** split the same-support twin Q12 (weights only) → hands that
  to A1b/F4. proves-group **only in concert**.

### A1b — Boltzmann-corrected line-weight ratios — GROUP IDENTITY (order |G|)
- **Def.** On the SAME F1 dumps (≥3 frozen β), weights r(x)=w(x)·e^{−βx} (single-plaquette
  mean-field cancels the leading Boltzmann tilt) → recover bare multiplicities / |G|.
  Geometric-mean-over-±t invariants are **rejected**: integer-j (even) characters
  χ_1,χ_2,… leak into the geo-mean and do NOT vanish as κ→∞ (κ→∞ is an *interacting* 2T
  gauge theory, not a mean-field product), so R1=√(p(+½)p(−½))/p(0) is not a
  β-protected group number. Use the odd-tilt-corrected *ratio set* instead.
- **κ→∞.** Ratios extrapolated 1/κ→0 at fixed β; require β-consistency across the ≥3 β.
- **Target.** 2T {1,8,6,8,1}, |G|=24, n(0)/n(±½)=6/8=0.75; **Q12 {1,2,6,2,1}, |G|=12,
  ratio 3.0** (factor-4 gap survives the trace-value tilt).
- **Rule.** CONFIRM if ratios → the |G|=24 pattern; REFUTE→Q12 if → |G|=12.
- **Artifact.** Mean-field is single-plaquette-exact only; 4D link-sharing shifts ratios in
  the ordered phase → this leg **constrains** |G| but the clean Q12 kill is completed by
  F4. Deep-frozen ordered branch (plaq~0.95) can pin all weight at +1 → read just above
  β_f where the ±½ line carries O(0.5) mean-field weight.
- **Feasibility/build.** ≈0 (analysis on the F1 histograms).
- **Cost.** ≈0 core-h.
- **Verdict.** SURVIVES (yes-with-fix, contested standalone). Necessary companion to F1;
  not mechanistically independent of it (same ½Tr distribution + moments).

### F4 — character / element-order fingerprint — GROUP IDENTITY (7-class, Z3)
- **Def.** Resolve the ω-valued Z3=2T/Q8 grading and the trace-degenerate class pairs via
  **per-config element order** or a **rep-2b/2c higher-irrep trace** channel beyond ½Tr
  (2b/2c are irreps of the finite group only — no SU(2)-spin subduction gives them, so they
  cannot come from ½Tr). **MB yes, GI yes.**
- **κ→∞.** Class-population vector → 2T class sizes; ω-phase sharpens.
- **Target.** 7 classes {1,1,6,4,4,4,4}, dims (1,1,1,2,2,2,3), **three 1-dims** with ω,ω².
  Distinguishes 2T from 2O (8 classes), 2I (9 classes), Q12/Q8/Dic6.
- **Rule.** CONFIRM if the three 1-dims + ω-phase + 7-class count resolve → residual =
  **2T=SL(2,3) uniquely**, closing the F1/A1b twin degeneracy. REFUTE if grading absent /
  wrong class count.
- **Artifact.** ½Tr is trace-degenerate → needs the order/rep-2b channel (not Re Tr).
  Element-order channel is the robust route.
- **Feasibility/build.** Small patch (element-order or rep-2b/2c trace); reuses F1 configs.
- **Cost.** few core-h local.
- **Verdict.** SURVIVES. The **only** leg that pins the full 7-class table; the finest
  group-ID step. Not mechanistically independent of F1/A1b.

### F3 — D=3 Wilson-loop screening selection rule — DYNAMICS / ORTHOGONAL group certificate
- **Def.** Rep-traced string tensions σ_{j′}, j′=½,1,3/2,2,3, ALL from ONE fundamental loop
  trace t via the SU(2) Chebyshev character χ_{j′}=U_{2j′}(t) (no rep_matrix): W_1=(4t²−1)/3,
  W_{3/2}=(8t³−4t)/4, W_2=(16t⁴−12t²+1)/5, W_3=U_6(t)/7. σ from jackknifed Creutz plateau +
  potential-slope dual estimator. Ratios r_{j′}=σ_{j′}/σ_{3/2}, with the Z2-N-ality-
  protected σ_{3/2} as the string-breaking-immune reference and σ_{½} the S/N anchor.
  **MB no** (probes the residual little group directly). **GI yes.** **D=3 MANDATORY**
  (discrete 2T deconfines in 4D → all σ=0, rule invisible).
- **κ→∞.** Track r_{j′}(κ) into the frozen region + a GH_FROZEN κ→∞ proxy. Screened j′=3:
  r_3→0 (positive **perimeter-law** fit W_3→c·e^{−μP}, c~1/7 — a falsifiable *positive*
  signal, not "unmeasurable~0"). H-charged: r_{½,1,3/2,2}→ finite.
- **Target.** (σ₂>0 ∧ σ₃→0) = 2T; σ₂→0 = Q8; σ₃ area-law = 2O/unbroken.
- **Rule.** CONFIRM iff σ₃/σ_{3/2}→0 (perimeter, gate r_3<0.10) WHILE σ₂/σ_{3/2}>0 (gate
  r_2>0.30) and σ_{½},σ_1,σ_{3/2} area-law. **Fixes (folded):** (i) certify σ_3 by beating
  the area fit with a perimeter fit (Δχ² threshold), not by decay-to-noise; (ii) gate on
  **σ_{3/2}>0 at every κ** to certify the residual 2T actually CONFINES in D=3 — β* must be
  a **two-criterion** choice (σ_fund a²∈[0.05,0.10] at κ=0 **AND** σ_{3/2}>0 deep in the
  Higgs phase), verified per-run; (iii) bound the spin-2 two-Higgs string-breaking scale
  R_break and require Rmax>R_break before quoting σ₂>0.
- **Artifact.** σ₂ is the weakest (heaviest, d=5) tension — Casimir-crush + string-breaking
  + an unverified residual-2T-in-D3 confinement window. If σ₂ is unresolved, F3 degrades to
  necessary-not-sufficient (proves σ₃→0, shared by 2T & Q8).
- **Feasibility/build.** New D=3 driver fork (`static_assert kDim==3`) + spin-ladder kernel
  (~1 dev-day); `src/screening.cpp` is the existing D=3 base with the potential/κ-prescan
  already wired.
- **Cost.** ~20–40 core-h (L≤16 local, L=24 lenore).
- **Verdict.** SURVIVES (yes-with-fix). The one **mechanistically orthogonal** group leg
  (confinement selection, not holonomy statistics, not freezing energetics) — a single
  flawed 1/κ extrapolation cannot fake it too. Real risk = NULL/inconclusive (σ₂), not a
  false positive (the rule is self-protecting).

### F7/S4 — LLR first-order freezing β_f — DYNAMICS (demoted to 2O/2I-exclusion + consistency)
- **Def.** From the LLR microcanonical a1(A)=d ln ρ/dA (A=Σ_pl(1−½Re Tr U_pl), extensive
  gauge action; **MB yes** — φ-independent; **GI yes**), reconstruct ln ρ(A), reweight to
  the **equal-WEIGHT** (Borgs–Kotecký) β_f — the interior-ln P-barrier equal-area split,
  NOT equal-height, NOT hot/cold hysteresis (a spinodal bracket). Read: latent heat
  Δe=e2−e1; interface barrier ΔF=ln P_peak−ln P_trough (=2σL³ for genuine first-order);
  β_f. S4 = the ORDER test (ΔF scaling); F7 = the β_f value.
- **κ→∞.** FSS β_f(κ,L)=β_f(κ,∞)−c/L⁴ over L∈{4,5,6}; then β_f(κ,∞) vs 1/κ → β_f(∞,∞).
  ORDER: fit **log ΔF vs log L**, require exponent 3±err **and** σ_eff=ΔF/(2L³)
  L-independent (not merely c>0 through the origin, which cannot falsify first-order).
- **Target.** β_f(∞,∞)→2.24(8) [literature]; 2O=3.26, 2I=5.82. First-order iff Δe>0 plateau
  and ΔF~L³ grows; crossover iff back-bend gate returns None / ΔF flat/shrinks.
- **Rule.** CONFIRM first-order + β_f→2.24 (excludes 2O/2I **by value**). **DEMOTION
  (adopted):** 2.24 is degenerate with the SU(2) crossover ~2.15 and the induced-adjoint
  line ~2.2 → this leg does **not** identify the group; group-ID is F1/A1b/F4 + F3.
- **Artifact.** (i) Spinodal≠transition — never read Δe from the raw hot/cold gap. (ii)
  **No-tunneling** ⇒ single-basin histograms have zero overlap in the coexistence gap ⇒
  no valid WHAM/peak-height-∝V from HMC ⇒ latent heat only from LLR equal-weight; also the
  center-flip U→−U is plaquette-invariant, so hysteresis carries no guarantee of straddling
  β_f. (iii) Window/clip systematic O(0.1–0.4): split at the physical ln P barrier minimum
  + interior-peak guard + frozen-edge clip [0.16,0.66] + straddle guard; report the window
  spread as the dominant error term. (iv) L=2 banned (back-predicts β_f=−5.3).
- **Feasibility/build.** `build/su2_llr` + `su2_llr_betaf.py` exist. **BLOCKER:** L6/L8
  cells branch-pin (on-disk L6 β_f=nan) — needs the **meet-in-the-gap two-pass seeding**
  port from `.llr_ref/llr.cpp` into `src/hmc/llr_hmc.hpp`+`src/su2_llr.cpp` (~half-day src
  build). L8 RM-saturates → route to muca-in-B on lenore.
- **Cost.** ~40–100 core-h LLR L4/L6 local; L8/muca on lenore; +optional canonical WS-A
  center-flip-heatbath cross-check (a *finite-κ* canonical gold anchor, NOT κ=∞).
- **Verdict.** SURVIVES (yes-with-fix). Proves-dynamics + 2O/2I-exclusion. Standing
  systematic risk: the repo β_f trend **rises** with L (1.91→2.27→2.30), the wrong sign for
  a clean 1/L⁴→2.24 approach, and is window-systematic-limited — the 2.24-vs-2O split is not
  yet resolved and depends on the meet-in-gap rebuild.

### A3+S2 — no-continuous-residual + matter-blindness control — CONTROL (graft from dynamics-first)
- **Def.** (S2) half-integer center order parameter |P_½| (center-faithful E′) via the
  **LLR-tunnelled conditional ⟨|P_½|⟩_e reweight** (never hot/cold-pinned), and its
  susceptibility χ_P, vs the integer |P_1| (N-ality-0, Z2-blind) control. (A3) coset
  zero-mode susceptibility χ_coset(0)=V_sp·Var(⟨d_p⟩) of the gauge-invariant plaquette
  coset field d_p=½Re Tr U_pl−(nearest 2T value), and its **volume scaling**. **MB yes**
  (half-integer/coset, φ-independent). **GI yes.**
- **κ→∞.** χ_coset(0) L-**saturates** (no ∝V) for a discrete residual; |P_½| lifts at the
  gauge β_f; |P_1| is NOT an order parameter (moves with κ). **Fix (folded):** read the
  massless-refutation from the **IR volume-scaling of χ_coset(0)** (linear, robust), NOT
  from a real-space m_V correlator — the naive vector-mass m_V is a documented **dead-end**
  (both phases massive → phantom Coulomb; ξ<1 lattice spacing deep-frozen). Relabel any
  correlator mass as a scalar 0++ coset mass, corroborator only.
- **Target.** SU(2)/2T coset = 3 broken, **0 unbroken continuous** generators → all 3 gauge
  bosons massive, χ_coset(0)→0 (L-saturating). Contrast SU(2)→U(1): one massless photon →
  χ_coset(0)∝V.
- **Rule.** CONFIRM if |P_½| jumps at the GAUGE β_f (not the matter β_loc) AND χ_coset(0)
  L-saturates. REFUTE→residual-U(1) if χ_coset(0)∝V; REFUTE "matter-driven" if |P| rides
  L_link (Elitzur artifact).
- **Artifact.** Elitzur (use pure |P|, never φ-dressed); hot-start non-equilibration (cold/
  annealed + √(2τ) inflation); center-flip modulus-invariance (use |P|, signed ⟨P⟩→0
  control); symmetric-L^4 floor ~L^{−(D−1)/2} (read the peak, not the absolute |P|).
- **Feasibility/build.** Near-free conditional-|P| channel on the LLR cells + coset
  accumulator; ~tens core-h L=16 volume-saturation point on lenore.
- **Cost.** near-free + ~tens core-h.
- **Verdict.** SURVIVES (contested — necessary-not-sufficient). Closes the **residual-U(1)**
  and **Elitzur/matter-driven** escape routes by a mechanism orthogonal to the histogram.
  Z2 is shared by Q8/2O/2I so it does NOT identify the group — corroborator.

**Legs considered and dropped:** raw single-link ½Tr histogram (gauge-variant, Elitzur);
raw χ_plaq as the freezing-order proxy (rises with κ — inter-spike weight redistribution,
falsified on disk); m_V vector mass and spin-3 V(R) (Casimir-crushed dead-ends); helicity
modulus Υ (redundant confinement obs); ⟨φ⟩/⟨cos⟩/|P_1| as Higgs order params (Elitzur /
center-blind). No pure-Z_N / κ=∞ / mode_zq endpoint is run in any leg.

---

## 4. The synthesized PROGRAM (top-ranked path, grafted)

**Base:** cheapest-decisive static-fingerprint × freezing battery (rank 1, mean 8).
**Grafts:** (i) the dynamics-first program's **β_f demotion** with the explicit
2.15-crossover / Bhanot–Creutz induced-adjoint degeneracy (§1.2); (ii) its **A3+S2
no-continuous-residual** leg (§3), with m_V replaced by χ_coset volume-scaling.

All frozen runs: rep=general[6] (spin-3 d=7), |φ|=1 `GH_FROZEN=1`, 2T-locking couplings
f2T={0.1287,0.1548,0.1835,0.2399,0.0056,0.1745,0.1130}, μ²=0.1134, `GH_GUPD` center-flip+
heatbath (tunnels the freezing barrier local HMC cannot cross), cold/annealed start with a
hot twin for equilibration certification (hot==cold gate).

### Ordered steps

| # | leg | role | new build | compute | where |
|---|---|---|---|---|---|
| **0** | S4 back-bend gate + F6/S2 matter-blindness overlay, READ-ONLY on-disk | control | none | **~0** | local |
| **1** | F1/F2 plaquette ½Tr histogram (support + w_gap→0) | group-ID | `GH_DUMP_PLAQHIST` accumulator (~40 lines) | 20–35 core-h | L≤8 local, L12 lenore |
| **2** | A1b Boltzmann-corrected weight ratios → \|G\| | group-ID | reuse Step-1 dumps | ~0 | local |
| **3** | F4 Z3 / element-order (7-class, kill Q12 twin) | group-ID | small rep-2b/element-order patch | few core-h | local |
| **4** | F7/S4 LLR first-order β_f, FSS+1/κ | dynamics | **meet-in-gap seeding port (BLOCKER)** | ~250 core-h | L4/L6 local, L8/muca lenore |
| **5** | A3+S2 χ_coset L-saturation + \|P_½\| decoupling | control | coset accumulator + conditional-\|P\| | near-free +~tens | L16 lenore |
| **6** | F3 D=3 screening (σ₂>0 ∧ σ₃→0) | dynamics/orthogonal | D=3 driver fork (~1 day) | 20–40 core-h | L≤16 local, L24 lenore |

**Total ≈ 300–400 core-h** + three src builds (plaquette-histogram accumulator,
meet-in-the-gap LLR seeding, D=3 screening driver). Trimmable to ~150 core-h if Step-6 is
deferred and Step-4 runs L4/L6 at κ=6 only.

### Cheapest-first (why Step 0)

Step 0 is **zero core-h, local, executable now** and lands **two independent fork-1 kills
before any spend**:
- run `su2_llr_betaf.py` + a back-bend/latent reader over the on-disk L4 LLR
  k{5,6,8,10,12}×3-seed files → is there a genuine first-order double-peak (a1(A)
  non-monotone, ≥3 crossings) at κ≥4, i.e. a discrete freeze vs a monotone-a1 crossover;
- overlay |P_½|/χ_P vs L_link/χ_link on the existing L6 (β,κ) grid → does |P_½| lift at the
  gauge β_f while staying flat across the matter line κ_c (Elitzur/Fradkin-Shenker clean),
  or does |P| merely ride L_link.

A clean double-failure (no back-bend anywhere **and** |P| co-jumps with matter) is strong
early Fork-1 evidence at no cost. Step 0 also scopes the live β_f systematics (on-disk L6
β_f=nan RM-pinning; L4 non-monotone/window-sensitive) so the meet-in-gap rebuild (the
Step-4 blocker) is de-risked before committing lenore core-h. Step 0 **cannot** identify
the group (Z2 is shared) — a pass only green-lights the group-ID legs.

### Fork decision tree

```
ROOT: does κ→∞ reproduce pure-2T?

STEP 0 (on-disk, ~0):  back-bend double-peak at κ≥4  AND  |P_½| matter-blind?
    NO / NO ─────────────────────────────► FORK-1  (crossover or matter-driven) — STOP
    YES ────► descend

STEP 1 (plaq ½Tr histogram):  w_gap → 0 in 1/κ?
    NO ──────────────────────────────────► FORK-1  (continuum survives = unbroken/weak SU(2))
    YES ► support check:
        ±½ absent (only {±1,0}) ───────────► FORK-1  (Q8 partial break / spin-2 soft-lock)
        ±0.7071 line ─────────────────────► FORK-1  (2O over-freeze)
        ±0.309/±0.809 ────────────────────► FORK-1  (2I)
        ±0.866 ───────────────────────────► FORK-1  (dicyclic Dic6)
        support == {±1,±½,0} ─────────────► descend  ( = {2T or Q12 twin} )

STEP 2 (Boltzmann-corrected weight ratios):  → |G|?
    |G|=12  {1,2,6,2,1} ──────────────────► FORK-1  (dicyclic Q12 twin)
    |G|=24  {1,8,6,8,1} ──────────────────► descend

STEP 3 (F4 Z3 / element-order):  three 1-dims + ω-phase + 7 classes?
    NO ──────────────────────────────────► FORK-1  (multiset-sharing impostor)
    YES ─────────────────────────────────► IDENTITY = 2T=SL(2,3) CONFIRMED

STEP 4 (LLR FSS + 1/κ):  first-order (ΔF~L³ grows, Δe>0) AND β_f(∞,∞)→2.24(8)?
    crossover / flat barrier ─────────────► FORK-1  (no latent heat)
    β_f → 3.26 / 5.82 ────────────────────► FORK-1  (2O / 2I)
    β_f → 2.24(8), barrier grows ─────────► DYNAMICS CONFIRMED  (2O/2I excluded by value)

STEP 5 (A3/S2):  χ_coset(0) L-saturates AND |P_½| jumps at gauge β_f (not β_loc)?
    χ_coset ∝ V ──────────────────────────► FORK-1  (residual continuous U(1))
    |P_½| rides L_link ───────────────────► FORK-1  (matter-driven / Elitzur) — revisit
    saturates + decoupled ────────────────► NO-CONTINUOUS-RESIDUAL CONFIRMED

STEP 6 (F3 D=3 screening):  σ₂ > 0  AND  σ₃ → 0  (σ_{3/2} > 0 gate)?
    σ₂ → 0 ──────────────────────────────► FORK-1  (Q8)
    σ₃ area-law ──────────────────────────► FORK-1  (2O / unbroken)
    σ_{3/2} → 0 ──────────────────────────► NULL (residual deconfined in D=3 — rule void)
    (σ₂>0, σ₃→0) ─────────────────────────► ORTHOGONAL selection CONFIRMED

FORK-2 (EMERGENCE) declared iff  Steps 1+2+3 (identity)  AND  Step 4 (dynamics)
     AND  Step 6 (orthogonal)  ALL fire, with Step 5 corroborating and all κ→∞
     extrapolations mutually consistent along the SAME freezing line.
     Any single leg failing routes to its labelled FORK-1 impostor verdict.
```

### Local/lenore split
Steps 0,2,3, and all analysis: **local** (15 GB shared desktop — light only). Step-1
L≤8, Step-4 LLR L4/L6, Step-6 L≤16: **local** at low thread count. Step-1 L12, Step-4 L8/
muca-in-B, Step-5 L16, Step-6 L24: **lenore** (ASK before deploy per directive; run as
OMP=1×many for throughput).

---

## 5. Falsification — stated to prevent a retraction cycle

Pre-registered so that a negative or ambiguous outcome is a *result*, not a moving target.
Three outcome classes are **distinct and non-negotiable**: **REFUTE** (a leg fires a
labelled Fork-1 branch), **NULL/INCONCLUSIVE** (a leg cannot reach its resolution at
achievable κ/L — reported as such, never upgraded to CONFIRM), **CONFIRM** (Fork-2, all
required legs pass jointly).

**Emergence to 2T is FALSIFIED (REFUTE) if any of:**
1. **No discrete break.** ρ(x) stays a Haar semicircle with w_gap not extrapolating to 0
   in 1/κ (fit an erfc/exp-in-√κ form; require w_∞ consistent with 0 at 2σ), OR the S4
   back-bend gate returns None at every κ≥κ*(~3.5) and ΔF is flat/shrinking with L with
   Δe→0. Verdict: crossover / unbroken weak-coupling SU(2). *(Not "we need more κ" — the
   1/κ intercept and the ΔF exponent are the pre-registered discriminants.)*
2. **Wrong residual by support.** ρ(x) shows a persistent (κ-growing, not tail-fading)
   line at ±0.7071 (→2O), ±0.309/±0.809 (→2I), or ±0.866 (→Dic6); OR ±½ is absent with only
   {±1,0} surviving (→Q8 partial break).
3. **Wrong order |G| / no Z3.** Boltzmann-corrected multiplicity ratios → |G|=12 (Q12), OR
   F4 finds no ω-valued Z3 grading / wrong class count.
4. **Wrong freezing coupling.** β_f(∞,∞) extrapolates to 3.26±band (2O) or 5.82 (2I), or
   nowhere near {2.24,3.26,5.82}.
5. **Surviving continuous residual.** χ_coset(0)∝V (a massless direction survives) → the
   residual is continuous (U(1)), not the discrete 2T.
6. **Transition is matter-driven.** |P_½| lifts at the matter β_loc (co-jumps with L_link),
   not the gauge β_f → Elitzur artifact, gauge sector not frozen.
7. **Wrong screening pattern.** σ₂→0 (→Q8) or σ₃ stays area-law (→2O/unbroken) in D=3.

**Guardrails against a retraction cycle (pre-committed):**
- **NULL ≠ REFUTE ≠ CONFIRM.** If the "frozen-yet-populated" window fails to exist at
  reachable κ (≤~12, bounded by the GH_GUPD center-flip cure validated only to κ≤8), or the
  ±½ minority lines cannot be resolved above the −1-line Poisson floor (~1e7 plaquettes
  needed), the honest verdict is **"inconclusive at reachable κ"** — never a downgraded
  CONFIRM and never a REFUTE. Likewise F3 with σ₂ unresolved is NULL, not Q8.
- **Thresholds fixed in advance:** w_gap→0 (2σ), σ_spike monotone shrink; r_3<0.10 &
  r_2>0.30 & σ_{3/2}>0; β_f window/clip spread carried as the *dominant* error term added in
  quadrature with the FSS+1/κ+0.08 literature band; ΔF exponent=3±err with L-independent
  σ_eff. A result inside its pre-stated band is accepted; outside is a labelled fork.
- **β_f is not a group verdict.** Because 2.24 ≈ the 2.15 crossover ≈ the induced-adjoint
  ~2.2 line, a β_f near 2.24 alone can NEVER be quoted as "2T"; it only excludes 2O/2I and
  corroborates. Reversing this (reading 2.24 as proof) is the specific retraction trap and
  is banned.
- **Consistency, not ab-initio derivation.** The battery CONFIRMS the residual group that
  the tuned spin-3 + 2T-locking potential put there by construction; it excludes
  Q8/2O/2I/Dic6/Q12/continuum/crossover to the stated resolution, but does not derive 2T
  from first principles. A Coleman–Weinberg realignment to the Q8 soft-lock is excluded only
  to the resolution of the ±½ spike (F1) + F4 — this scope limit is stated up front so a
  later "but you assumed the couplings" objection is not a retraction.
- **Single-extrapolation hedge.** Axis-I (F1/A1b/F4) reduces to one ½Tr distribution + its
  moments; the verdict requires it to agree with the mechanistically orthogonal F3 (D=3
  screening) and the independent F7/S4 freezing before Fork-2 is declared. A common
  frozen-phase systematic in ½Tr (equilibration, center-flip contamination, kernel
  mis-model) that F3/F7 do not share cannot, by the conjunction rule, produce a false
  CONFIRM.

---

*All group-theory targets in §2 and §3 are reproducible read-only from
`src/rep/finite_subgroups.hpp gens_2T` via `close_group` (24 elements, det=+1, unitary).
No pure-2T / κ=∞ / mode_zq simulation appears anywhere in this program; β_f=2.24(8) is the
literature value (Gustafson–Lamm–Lovelace arXiv:2208.12309), reached by finite-κ
extrapolation and compared, never simulated.*
