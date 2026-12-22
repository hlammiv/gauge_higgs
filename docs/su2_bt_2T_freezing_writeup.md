# Higgs-route digitization SU(2)→2T: the freezing line plateaus at β_c ≈ 2.27 ≈ pure-2T 2.24

> **★★ CORRECTION 2026-12-22 (Stage 0, orbit shape measured). The β_c values in this document are not 2T freezing.**
> These runs froze only |φ|=1 with an effective f₂≈0.25, which leaves φ free to change gauge orbit. Measuring the orbit
> shape V₂ (0 on the 2T orbit, 4/21=0.1905 on the m=0 orbit, stabilizer U(1)) at L=4 and 6 shows:
> - **κ=8, 12, cold start:** the "ordered" branch sits on the U(1) orbit (V₂=0.191) at every β from 0.4 to 2.4.
>   Its strong-coupling slope P/β at κ=12 is 0.48–0.49 (U(1): 1/2), not 0.25 (finite subgroup). At κ=8 it is 0.39–0.40.
> - **κ=8, 12, hot start:** the branch sits near the 2T orbit (V₂≤0.006) but gauge-disordered. So the old "transition" at
>   these κ separates 2T-orbit-disordered from U(1)-orbit states.
> - **κ=5:** the ordered side is on the U(1) orbit; the disordered side is on neither (V₂≈0.15).
> - **With f₂=10κ** all 12 runs stay near the 2T orbit (V₂≤0.02) and the U(1) branch is gone.
>
> Not tested: κ=6, 7, 10, 16, and which branch is the true equilibrium. The potential must grow with κ (f₂∝κ).
> Data and table: `stage0/`, `scripts/stage0_analyze.py`. Replacement program: `docs/matching_campaign_plan.md`.

> **★ CORRECTION 2026-07-16 (direct coexistence).** The β_c ≈ 1.85 headline BELOW is WRONG — it was a
> Maxwell equal-area estimate whose interpolated unstable middle biased it ~0.4 low. Building the line with
> **direct phase coexistence** (a pre-seeded ordered|disordered interface evolved at fixed β — removes the
> nucleation barrier that defeated LLR/muca/Maxwell) gives the corrected result:
>
> - **β_c PLATEAUS at ≈ 2.27 for κ ≳ 10 = pure-2T Wilson 2.24 within uncertainty.** κ→∞ ≈ 2.24: the Higgs
>   route digitizes at essentially the TEXTBOOK freezing coupling; the *net* induced shift is small.
> - **Critical endpoint at κ ≈ 4.5**: κ≲4.5 is a smooth SU(2)-like CROSSOVER (no transition); first-order
>   freezing begins at κ≈5.
> - **Induced-coupling dip κ≈5–8**: β_c dips to ~1.8–2.0 just above the CEP (Bhanot–Creutz γ₃∼κ⁴ lowers it)
>   before the saturation plateau at 2.27. Non-monotonic β_c(κ), confirmed at L=12.
> - **FSS**: coexistence plaquette at (κ=16,β=2.2) is L-independent (0.62 across L=6,8,10,12) ⇒ β_c≈2.2–2.3
>   is the infinite-volume value; L=12 deterministic anchors (κ=5,8,16) sit on the multi-seed line.
> - **The earlier β_f≈1.0 (muca/anneal) was the ORDERED SPINODAL**, not β_c. Methods in `src/gh_string.cpp`
>   GH_COEX / GH_JARZ. Figure: `su2_bt_2T_phase_diagram.png`. Scripts: `su2_bt_{coex_analyze,ms_analyze,pd_final}.py`.
>
> Everything below is the superseded 1.85 synthesis, kept for the reasoning trail.

---

**Status: draft-quality synthesis (2026-07-13) — SUPERSEDED, see correction above.** Result-level writeup of
the SU(2)+spin-3-Higgs → binary tetrahedral (2T) freezing study. Companion notes:
`su2_bt_variant_action_to_2T.md` (variant-action → discrete-group mechanism + citations).

## Summary (SUPERSEDED)

We reach the binary-tetrahedral (2T = SL(2,3), order 24) gauge theory *dynamically*, by condensing a
frozen spin-3 Higgs whose VEV little group is 2T — the first lattice realization of SU(2)→2T by an
explicit Higgs rather than by imposing the discrete action by hand. The observable is the **first-order
freezing (bulk) transition** of the resulting theory. Its equal-weight (Borgs–Kotecký) critical
coupling was estimated (Maxwell construction, since superseded) as

> **β_c(κ=16) ≈ 1.85** — NOW CORRECTED to ≈2.27 by direct coexistence (see banner above; the Maxwell
> interpolated-middle biased this ~0.4 low, and κ→∞ DOES approach pure-2T 2.24).

The frozen Higgs induces ferromagnetic higher-representation plaquette couplings (Bhanot–Creutz) that
**saturate** at large κ (because |φ|=1 fixes the on-site correlator M=⟨φφ†⟩=𝟙/7 by Schur) — this
saturation mechanism is correct and explains the β_c plateau, but the plateau sits at ≈2.27 (≈pure-2T),
not 1.85.

## 1. Setup and question

Frozen |φ|=1 spin-3 Higgs (rep {6}, d=7), D=4, μ²=0.113, multi-invariant potential with the locking
couplings FC = 0.1287,0.1548,0.1835,0.2399,0.0056,0.1745,0.1130 (from `locking_couplings.md`;
2T-singlet VEV, 3 gauge Goldstones + massive T-triplet). Wilson gauge action S_g=(β/2)Σ(2−ReTr U_p),
β=4/g². Envs `GH_FROZEN`, `GH_GUPD=4,1,2`, driver `build/gh_string`.

The digitization question: a discrete-subgroup gauge theory has a first-order **freezing** transition
at weak coupling (Petcher–Weingarten 1980; for 2T at β_f≈2.24, Gustafson–Lamm 2022). Reaching 2T by a
Higgs, **where does the freezing sit, and does κ→∞ reproduce 2.24?**

## 2. Methods

**Two metastable branches, not tunneling.** The transition is strongly first-order (latent heat
Δ⟨plaq⟩≈0.4); plain HMC cannot tunnel it, and **neither can LLR nor even L=4**: the intermediate-plaquette
interface states are entropically unsamplable on these volumes (in LLR the restraint slope a₁ blows up to
~400 as the config flees the target-e; at L=4 the two phases stay 0.4 apart with no bimodality). We
therefore never sample the interface. We use `GH_ANNEAL`, a config-chained β-ramp (cold-descending →
ordered branch; hot-ascending → disordered branch) to trace the two *stable* branches cleanly, branch-ID
by the 2T order parameter P_2T (deconfined >0.1 vs confined <0.1; plaquette alone fails — the branches
nearly cross in ⟨plaq⟩).

**Equal-weight β_c by Maxwell construction** (`scripts/su2_bt_maxwell_betac.py`). On the S-shaped β(e)
equation of state (e=1−⟨plaq⟩), β_c solves ∫_{e1}^{e2}β(e)de = β_c(e2−e1) with e1,e2 the coexisting phase
energies — the free-energy-degenerate point, using only the two stable branches (the tiny unstable middle
is interpolated; systematic <0.01 because the spinodals nearly meet in e). Latent heat = the plaquette
gap between coexisting phases. Cross-checked robust against branch-ID threshold, wing trimming, and a
tested-negligible disordered-branch "contamination" (measured plaq matches the clean EOS to ±0.008).

**FSS:** the same two-branch Maxwell at L=4, 6, (8 pending).

## 3. Results

### 3.1 β_c(κ=16) ≈ 1.85 — and it is NOT the spinodal
The equal-weight β_c=1.853 sits ~0.8 **above** the ordered spinodal (~1.05) that the earlier
χ-peak/E1-jump analyses reported. Those signals read the lower edge of a very wide hysteresis loop
(ordered spinodal ~1.1, disordered spinodal ~2.4); the true transition is the equal-weight point.
Coexisting phases: ⟨plaq⟩_ord=0.85, ⟨plaq⟩_dis=0.46, latent heat 0.39. (`su2_bt_maxwell_k16_betac.png`.)

### 3.2 β_c(κ) plateaus; latent heat constant — no critical endpoint
| κ | 10 | 12 | 16 | 20 |
|---|----|----|----|----|
| β_c | 1.78 | 1.81 | 1.85 | 1.85 |
| Δ⟨plaq⟩ | 0.40 | 0.39 | 0.39 | 0.39 |

β_c rises slightly κ=10→16 then **flattens** (1.853→1.847 across κ=16→20); the latent heat is
**constant** — the transition stays strongly first-order and shows **no weakening toward a critical
endpoint** anywhere in κ=10–20. So β_c neither climbs to 2.24 nor descends to a termination; it **parks at
≈1.85**. (`su2_bt_betac_kappa_trend.png`.)

### 3.3 FSS → β_c(∞) ≈ 1.89
β_c(L=4)=1.70, β_c(L=6)=1.85. A 1/L⁴ (4D bulk) extrapolation gives **β_c(∞)≈1.89**, and the L=6 value is
already close (fast convergence). Latent heat ≈0.41 (L=4), 0.39 (L=6) — stable, genuinely first-order in
the infinite-volume limit. **L=8 is running to make this a 3-point extrapolation.** Two independent lines
(κ-plateau and FSS) both give ≈1.85–1.9, decisively below 2.24.

### 3.4 The mechanism, and a parameter-free onset match
The mixed SU(2) action restricted to 2T links is exactly a 2T gauge action, γ_r=Σ_j β_j m_{j,r} via the
SU(2)→2T branching (χ_½→2, χ₁→3, χ₃→1⊕3⊕3). Wilson feeds the 2T-doublet γ₂; the spin-3 Higgs induces the
2T-triplet γ₃. Because |φ|=1 makes the on-site correlator **M=⟨φφ†⟩=𝟙/7 by Schur (potential-independent,
verified numerically)**, the leading induced coupling is γ₃^{2T}=4κ⁴/7⁴, which **crosses O(1) at κ≈4.9 —
exactly where the measured freezing curve begins its descent** (`su2_bt_gamma3_vs_betaf.png`), with no fit
parameters. At large κ the frozen-Higgs correlators are κ-independent, so γ_r **saturate** rather than
grow or vanish — the microscopic reason β_c plateaus. (Full derivation: `su2_bt_variant_action_to_2T.md`.)

## 4. Interpretation

- **It is the freezing (bulk) transition, not deconfinement.** Pure 4D SU(2) has no transition, only a
  strong→weak crossover; the discrete theory's only true boundary is freezing (links pin to 2T), and
  P_2T orders in the *frozen* phase. β_c is a lattice/digitization object, same status as 2.24.
- **Renormalized coupling.** κ→∞ ≠ 2.24: the induced γ_r saturate (they don't vanish), so the Higgs
  route freezes at a permanently scheme-shifted coupling ≈1.85. This is fully consistent with the
  concavity/Clausius–Clapeyron constraint — at large κ the Higgs saturates on *both* branches, ΔL_link→0,
  so dβ_c/dκ→0 and the line *flattens* (no bend-up, no termination needed).
- **Digitization cost.** 2T's SU(2)-mimicking window was already ~zero (β_f=2.24 ≈ scaling onset 2.2);
  the induced coupling pushes freezing to 1.85 < 2.2, **closing it entirely** at these κ — the Higgs
  route to 2T freezes before it can mimic SU(2). (The larger crystal groups 2O/2I, with wide windows at
  3.26/5.82, are where the induced-coupling cost may or may not be survivable — the natural sequel.)

## 5. Literature context
Bhanot–Creutz (PRD 24, 3212, 1981): mixed fundamental-adjoint SU(2) action, first-order bulk line +
critical endpoint near the Wilson axis. Petcher–Weingarten (PRD 22, 2465, 1980): T̄/Ō/Ī gauge theories,
each two-phase with one first-order freezing at β 2.24/3.26/5.82 (the genuine three-phase
confined/Coulomb/frozen structure is abelian Z_N only — U(1) has a Coulomb phase, SU(2) does not).
Gustafson–Lamm (PRD 106, 114501, 2022): BT freezing = our 2.24 anchor. Hartung et al. (EPJC 82, 237,
2022): no dense subgroup chain ⇒ subgroup digitizations must freeze. Fradkin–Shenker (PRD 19, 3682,
1979): frozen-Higgs framework. No prior work dynamically Higgses SU(2)→2T — this route is new.

## 6. Caveats and open threads
- **FSS is two-point** until L=8 lands (running); the 1/L⁴ form and β_c(∞)≈1.89 need the third point.
- **Route 3 (analytic):** compute the *saturated* γ_r from the condensed frozen Higgs (M=𝟙/7 the input)
  and show it predicts β_c≈1.85 — the analytic partner to the plateau. Not yet done.
- **Critical endpoint** (if any) is beyond κ=20; the CC picture would place it at larger κ where ΔL_link
  has fully vanished, but the constant latent heat gives no evidence for one in reach.
- **Sequel:** 2O (spin-4) / 2I (spin-6), whose wide SU(2) windows make the induced-coupling shift the
  decisive digitization question.
