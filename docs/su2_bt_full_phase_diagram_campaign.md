# SU(2) + spin-3 Higgs → 2T : full (β,κ) phase-diagram campaign

**Goal.** Map the entire (β,κ) phase diagram of 4D SU(2) gauge + a frozen (|φ|=1) Higgs in the
spin-3 irrep ({6}, d=7), whose 2T-locking potential Higgses SU(2) → 2T (binary tetrahedral,
|G|=24) as κ→∞, and establish — without ever simulating a pure-2T anchor — that the κ→∞ limit
reproduces pure-2T lattice gauge theory including its bulk transition at β_c = 2.24(8)
(Gustafson–Lamm arXiv:2208.12309).

Fixed parameters: rep=general[6] (spin-3, d=7), μ²=0.113, FC =
{0.1287,0.1548,0.1835,0.2399,0.0056,0.1745,0.1130}, env `GH_FROZEN=1`, `GH_GUPD=4,1,2`
(center-flip + Metropolis link update). Driver `build/gh_string`. Convention: S_g=(β/2)Σ(2−ReTr U_pl),
β=4/g² — the SAME convention 2.24(8) is quoted in (verified, no factor bug, gauge_wilson.hpp:46).

Status 2026-07-11: group identity DONE (κ→∞ residual = 2T, confirmed); the freezing line located at
moderate κ; the corrected structural picture below replaces the earlier "three sharp phases" story.
This doc is the campaign spine; companions: [su2_bt_finitek_diagnosis.md] (artifact history),
[su2_bt_emergence_identification.md] (the no-anchor identification program).

---

## 1. The corrected structural picture (what we are mapping)

The plane has **exactly one genuine phase transition** (a first-order line that terminates at a
critical endpoint) plus a set of **crossovers**. That the boundaries are mostly crossovers is itself
a result — it replaces the earlier "confined / weak-coupling / Higgs = three sharp phases" reading.

```
   β
 2.5 |   confined          |  weak-coupling (SU(2))
     |   (SU(2))    β_X≈2.15 ridge (CROSSOVER, ~κ-indep)
 2.24|- - - - - - - - - - - - - - - - - - - - - - - - - -●  pure-2T bulk transition (κ=∞)
     |                              ___...---'''            (first order, 2.24(8))
 2.0 |                    triple ___/   CROSSOVER leg (rises to 2.24, CC-free)
     |            κ*≈3.5  ●------/                          ↑ reduced-2T deconfinement
 1.5 |                    |first-order                        (sharp only at κ=∞)
     |                    | FREEZING line β_f(κ)
 1.0 |                    |  (descends, WEAKENS)  ○ critical endpoint (latent heat→0, κ~10-15)
     |                    |  χ_plaq 132→47→21
 0.5 |    links NOT       |        links LOCALIZED onto 2T (κ-driven CROSSOVER, no β-boundary)
     |    localized       |        2T-confined (small β) | 2T-deconfined (large β)
   0 +--------------------+----------------------------------------------→ κ
     0       (crossover in κ: SU(2) → 2T-localized, sharpening)          ∞
```

Key facts behind this picture (all established this campaign; see §3):
- **Localization onto 2T is a κ-driven CROSSOVER, not a line.** The unitary-gauge link probe shows 2T
  spikes across a broad β range at κ≳8 (above AND below the freezing), sharpening monotonically from
  continuum (κ≲1) to sharp spikes (κ≳8). It has **no β-boundary** — at β=0 the hopping alone localizes
  the links (Haar over 2T). So it is not a phase line and does not "stop" anywhere.
- **The freezing line β_f = the reduced-2T deconfinement.** Since the links are already 2T on both sides
  of β_f, β_f is where the (already-localized) 2T gauge field ORDERS (2T-confined → 2T-deconfined). Its
  matter jump Δ_b>0 is the coset fluctuation |ξ| tightening across the gauge ordering (L_link ~ 1−2|ξ|²),
  not a localization onset.
- **The first-order line descends, weakens, and TERMINATES at a critical endpoint.** CC with Δ_b>0
  (0/250 pairs negative) forces dβ_f/dκ<0 — it cannot bend up. But the latent heat is collapsing
  (χ_plaq 132→47→21 at κ=4/6/8), so it ends at a critical endpoint (~κ 10-15, β~1.0), NOT at 2.24.
- **2.24 is reached by the CROSSOVER, not a bent first-order line.** Above the critical endpoint the
  reduced-2T deconfinement is a crossover (no latent heat ⇒ CC-free ⇒ free to move); as κ→∞ the coset
  fluctuation vanishes, the crossover sharpens back into a first-order transition, and its position
  slides up to 2.24. The boundary is check-mark shaped: first-order down (CC) + crossover up (CC-free).
- **Why β_f alone can never label the group / the transition.** 2.24 ≈ the SU(2) bulk crossover ~2.15 ≈
  a Bhanot–Creutz induced-adjoint line ~2.2 (the center-blind spin-3 Higgs induces an adjoint plaquette
  term). So the transition COUPLING is degenerate; the GROUP identity is carried by the link-holonomy
  observables (§3), never by β_f.

---

## 2. Phases / regions and the boundaries between them

| region | links | 2T gauge field | reached from |
|---|---|---|---|
| SU(2) confined | not localized | — | small κ, small β |
| SU(2) weak-coupling | not localized | — | small κ, large β |
| 2T-confined (Higgs) | localized on 2T | disordered | large κ, small β |
| 2T-deconfined (Higgs) | localized on 2T | ordered | large κ, large β |

Boundaries: **β_X≈2.15** SU(2) bulk crossover (confined↔weak); **localization** κ-crossover
(SU(2)↔2T-localized, no β-boundary); **β_f** the first-order freezing line = reduced-2T deconfinement
(2T-confined↔2T-deconfined), terminating at a critical endpoint then continuing as a crossover to 2.24;
**triple region** κ*≈3.5 where β_X, the localization onset, and β_f converge. Fradkin–Shenker: for this
center-blind (N-ality-0) rep, confined and Higgs may be analytically connected — to be tested (§6.5).

---

## 3. Observable + tool inventory

**Have (matter-blind gauge / holonomy):**
- `χ_plaq` specific heat — freezing line location + strength (latent heat → critical endpoint).
- `|P_fund|` fundamental Polyakov (Z₂ center) — tracks the gauge ordering (corr 0.86 w/ plaq, 0.29 w/ L_link;
  matter-blind, verified via the ordered-matter/disordered-gauge quadrant).
- LLR-in-A (`build/su2_llr`, `su2_llr_betaf.py`) — equal-weight (Borgs–Kotecký) β_f + latent heat Δ_P at
  small L (density of states; no tunneling needed). Meet-in-the-gap seeding needed for L6/L8 (blocker).
- `σ_fund` Creutz χ(2,2) — 3-tier confinement classifier (needs L≥12 to quote).
- Gate suite `su2_bt_gates.py` — pre-registered acceptance gates (G-BRANCH/CRAWL/INTERIOR/BRACKET/RUNLEN);
  every β_f number must pass.

**Built this session (group identity + localization):**
- Unitary-gauge single-link ½Tr histogram (`GH_DUMP_LINKHIST`, src/measure/unitary_gauge_link.hpp):
  align φ→VEV per site (residual = 2T, preserves ½Tr), histogram the reduced link. Resolves the 2T
  spikes {−1,−½,0,½,1} that the gauge-invariant plaquette washes out (4-link smearing). CONFIRMED 2T.
- Nearest-2T assignment (`GH_DUMP_LINK2T`): classify each reduced link to its nearest 2T element in
  full SU(2), count → kernel-free weights + a `closeness` histogram (empirical localization measure).
- Weight analysis: physical MC kernel (`su2_bt_linkhist_mckernel.py`, exact x=cosθ_h cos(|ξ|/2)−
  sinθ_h sin(|ξ|/2)(ξ̂·n̂), isotropic ξ) → weights {1,8,6,8,1}; model-free valley integration; kernel-free
  counting. Three independent roads.

**Must build (the two enablers that unlock the rest):**
- **E1 — reduced-2T observables (~½ day).** Project links → nearest 2T element (machinery exists), then
  compute the projected config's plaquette specific heat + Polyakov. Measures the 2T deconfinement
  INCLUDING above the critical endpoint where it is a crossover (the full-SU(2) χ_plaq is blind there).
- **E2 — 2T-coset jump move (~1 day).** Propose U_link → g·U_link, g∈2T (matter-invariant: D⁽⁶⁾(g)v=v ⇒
  ΔS_hop=0; only ΔS_gauge). Fixes large-κ equilibration (the naive Metropolis cannot hop between the 24
  2T elements past the ~κ hopping barrier). Validated offline (emergence-identification E9). Unlocks
  both the precision weights AND the crossover leg at κ=16–32.

---

## 4. What is ESTABLISHED vs OPEN

**Established:**
- κ→∞ residual gauge group = full 2T=SL(2,3): support {−1,−½,0,½,1} (kills Q8/2O/2I/Dic6/continuum) +
  weights {1,8,6,8,1} (kills Q12 twin, 10× χ²) + κ-control (spikes turn on with κ = physical localization).
- The freezing line β_f(κ) at κ=4–12, gated; it is first-order and WEAKENING (χ_plaq 132/47/21 at k4/6/8).
- All the earlier "β_f rises to 2.24" signals were artifacts (LLR seam + canonical first-passage), killed.
- The transition is matter-blind gauge ordering; β_f value is degenerate (crossover/induced-adjoint) and
  never a group label.

**Open (the campaign deliverables):**
- U1 Where is the **critical endpoint** (latent heat → 0)? (extrapolate χ_plaq 132→47→21).
- U2 Does the **crossover leg reach 2.24** as κ→∞, or plateau below (digitization misses the scale)?
- U3 Is the freezing/reduced-2T-deconfinement line **the same object** as β_f? (E1 consistency check).
- U4 **Fradkin–Shenker connectivity**: are confined and Higgs analytically connected?
- U5 Precision **weights** {1,8,6,8,1} to a quotable error (needs E2 + large κ).
- U6 The **triple point** κ* and the SU(2) β_X ridge at small κ.

---

## 5. The campaign — five phases

All frozen runs: `GH_FROZEN=1 GH_GUPD=4,1,2`, cold/annealed start with a hot twin (hot==cold equilibration
gate). No pure-2T / κ=∞ / mode_zq anchor anywhere — extrapolate finite-κ and COMPARE to 2.24(8)/group
theory only. Every β_f through `su2_bt_gates.py`. Local (15 GB shared) for small-L LLR + all analysis;
lenore (32-core, ASK before each deploy) for the grid, large-L FSS, κ≥16.

### Phase 0 — build the enablers (unblocks everything)
E1 reduced-2T observables, E2 2T-coset jump move. Unit-gate E2: at κ=8 it must reproduce the same
localization/weights as the current sampler; at large κ it must round-trip all 24 elements
(closeness-uniformity check). ~1.5 dev-days. LOCAL build.

### Phase 1 — coarse map (locate every feature)
Canonical grid β∈[0.4,2.8]×0.1, κ∈{0,1,2,3,3.5,4,5,6,8,10,12,16}, L=6 (hot+cold), measuring the FULL
set: χ_plaq, |P_fund|, L_link/χ_link, σ_fund, + E1 reduced-2T specific heat/Polyakov + closeness. Output:
first-order line, β_X ridge, localization onset, triple region, and the crossover leg above the endpoint.
~200–300 core-h, lenore. *Decision:* delineates which features are transitions vs crossovers.

### Phase 2 — the freezing line + its critical endpoint (U1)
LLR-in-A equal-weight β_f + latent heat Δ_P and interface barrier ΔF along κ=3.5→15, L=4/6 (L8 spot via
muca-in-A). Requires the meet-in-the-gap seeding port (blocker). Track Δ_P(κ), ΔF(L)~L³ (first-order) →
extrapolate latent heat → 0 to LOCATE THE CRITICAL ENDPOINT. FSS β_f(κ,∞)=β_f−c/L⁴ where first-order.
~150–250 core-h. *Decision:* endpoint κ_end located ⇒ Phase 3 reads the crossover above it; if latent
heat does NOT vanish by κ=15, the line is longer-lived — extend.

### Phase 3 — the crossover leg → 2.24 (U2, the digitization-scale verdict)
Above κ_end: reduced-2T deconfinement CROSSOVER (E1 specific-heat inflection / Polyakov half-rise) tracked
at κ=16,24,32 with the E2 coset-jump sampler (correct large-κ equilibration). Extrapolate the crossover
position β_dec(κ)→β_dec(∞) and COMPARE to 2.24(8). ~200–400 core-h, lenore. *Pre-registered fork:*
β_dec(∞)→2.24(8) ⇒ digitization reproduces the 2T transition scale; β_dec(∞) plateaus below ⇒ digitization
reproduces the GROUP but not the SCALE (a real, publishable negative). Cross-check vs 2O=3.26/2I=5.82 excl.

### Phase 4 — localization + precision weights (U5)
Closeness map (κ-crossover) across the plane from Phase 1. Precision weights: E2 coset-jump at κ=8,12,16,24,
small β, high stats, L4+L6; three independent extractors (physical kernel / valley integration / kernel-free
counting) must agree; extrapolate to σ→0 (κ→∞) for the quotable {1,8,6,8,1} ± error. ~80–150 core-h.

### Phase 5 — SU(2) sector, connectivity, assembly (U4, U6)
β_X ridge at small κ (χ_plaq/σ_fund, L6/L8). Fradkin–Shenker connectivity: attempt to route confined→Higgs
around the endpoint without crossing a singularity (Wilson-line / free-energy continuity). Triple point κ*
from where β_X, localization onset, β_f converge. Assemble the full diagram (successor to su2_bt_master3.py)
with every feature tagged {first-order / critical-endpoint / crossover} and every κ→∞ number
extrapolated-and-compared. ~100–150 core-h + analysis. LOCAL assembly.

**Total ≈ 800–1300 core-h** + ~1.5 dev-days (E1, E2), essentially all lenore, per-deploy sign-off.

---

## 6. Pre-registered outcomes (so nothing triggers a retraction)

Three outcome classes, non-negotiable: **CONFIRM** (feature located to stated resolution), **NULL/
INCONCLUSIVE** (not reachable at achievable κ/L — reported as such, never upgraded), **REFUTE** (a
pre-stated fork fires). Specifically:
- Critical endpoint: located iff Δ_P and ΔF/L³ extrapolate to 0 at a finite κ_end with error bar; if they
  do not vanish by κ=15, report "endpoint beyond κ=15", not "no endpoint".
- Crossover → 2.24: β_dec(∞) inside 2.24(8) ⇒ CONFIRM scale; >2σ below and stable ⇒ REFUTE-scale (digitization
  misses the coupling); unresolved at κ≤32 ⇒ NULL.
- Group: already CONFIRMED 2T; the weights leg only sharpens the error, cannot un-confirm the support.
- β_f is NEVER a group verdict and NEVER quoted as "2T" — banned (the specific retraction trap).
- No bend-up of the first-order line is asserted anywhere (CC forbids it); 2.24 is reached only via the
  crossover leg.

---

## 7. Immediate next actions

1. Build **E2 (coset-jump move)** — highest leverage (serves weights + crossover leg + large-κ equilibration).
2. Build **E1 (reduced-2T observables)** — small extension of the nearest-2T accumulator already in
   src/measure/unitary_gauge_link.hpp.
3. Finish the in-flight weight-extraction runs (su2_bt_B/link2t, linkhist_w) and fold into Phase 4.
4. Phase 1 coarse map on lenore (sign-off), then Phases 2–3 (the endpoint + the 2.24 verdict).
