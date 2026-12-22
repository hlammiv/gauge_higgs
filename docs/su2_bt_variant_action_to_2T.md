# From the SU(2) variant (mixed-rep) action to the discrete 2T gauge action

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

How a frozen spin-3 Higgs turns SU(2) lattice gauge theory into a **binary-tetrahedral (2T)**
gauge theory, why the deconfinement/freezing coupling is *renormalized* (Bhanot–Creutz), and what we
can and cannot yet claim about the κ→∞ limit vs the pure-2T value β_c = 2.24(8) (Gustafson–Lamm).

Companion to `su2_bt_phase1_results.md` (the β_f(κ) descent) and the L=6 free-energy result
β_c(κ=16) ≈ 1.85 (`su2_bt_maxwell_k16_betac.png`, `scripts/su2_bt_maxwell_betac.py`).

---

## 1. Freezing constrains the links to 2T

Deep in the Higgs phase, the frozen |φ|=1 spin-3 scalar (rep {6}, d=7) in unitary gauge forces each
link into the stabilizer of the VEV direction — the little group **H = 2T = binary tetrahedral =
SL(2,3), order 24**. The broken SU(2)/2T coset modes acquire mass ~√κ and freeze out; the plaquette
U_p = ∏(4 links) ∈ 2T. Which-H lives in the VEV *direction*, not the modulus — see
`frozen_scale_digitization_rationale.md`.

## 2. The transformation is exact: character restriction (branching)

The gauge action is a sum of representation characters,
`S = Σ_j β_j χ_j(U_p)` (Wilson = the j=½ term; higher j are induced, §3). For U_p ∈ 2T, each SU(2)
character **restricts to a sum of 2T-irrep characters** (branching). 2T has 7 irreps: singlets 1,1′,1″;
doublets 2,2′,2″; one triplet 3. The relevant branchings (computed from χ_j(θ)=sin((2j+1)θ/2)/sin(θ/2)
at the 2T class angles; confirmed by the massive spectrum in `locking_couplings.md`):

| SU(2) rep | dim | → 2T irreps |
|-----------|-----|-------------|
| j=½ (fund)      | 2 | **2** |
| j=1 (adjoint)   | 3 | **3** |
| j=3/2           | 4 | 2′ ⊕ 2″ |
| j=2             | 5 | 3 ⊕ 1′ ⊕ 1″ |
| **j=3 (Higgs)** | 7 | **1 ⊕ 3 ⊕ 3** |

(The j=3 row is exactly the `locking_couplings.md` "A0 singlet + T-triplets": 7 = 1⊕3⊕3, with the
singlet = VEV/radial, one triplet eaten as the 3 gauge Goldstones, one triplet massive.)

Substituting and regrouping,
```
S = Σ_j β_j χ_j|_{2T}(U_p) = Σ_j β_j Σ_r m_{j,r} χ_r^{2T}(U_p)
  = Σ_r ( Σ_j β_j m_{j,r} ) χ_r^{2T}(U_p)  ≡  Σ_r γ_r χ_r^{2T}(U_p).
```
This `Σ_r γ_r χ_r^{2T}(U_p)` is the **most general 2T-invariant plaquette action** (a class function on
2T). So the variant SU(2) action *is* a 2T gauge action, and the map is the **branching matrix**:
**γ_r = Σ_j β_j m_{j,r}.** Wilson (β_½) feeds the 2T-doublet coupling γ₂; the induced spin-3 term feeds
the 2T-triplet coupling γ₃ (plus an inert additive constant from the χ₁=1 piece).

## 3. The induced couplings (Bhanot–Creutz) and their sign

Integrating out (or fluctuating) the Higgs generates closed Wilson loops. The smallest gauge-invariant
loop is the plaquette (4 hops), so the **leading induced term is**
```
γ_R^ind ≈ c_R · κ^4 · χ_R(U_p),   c_R > 0   (ferromagnetic),
```
(standard hopping/character expansion; Drouffe–Zuber, Phys. Rep. 102, 1 (1983); Montvay–Münster). Our
spin-3 Higgs induces γ_{j=3} directly, which branches to the **2T-triplet channel γ₃** (§2). Positive
γ₃ favors ordered plaquettes → it *adds to* the effective ordering → the freezing/deconfinement
transition occurs at **lower bare Wilson β**. This is the mechanism behind the measured descent
β_f(κ): 2.20 (κ=0) → ~1.85 (κ=16). At small κ the κ⁴ onset drags β_f down; at large κ the coset locks
and the effect changes character (§5).

This is precisely **Bhanot & Creutz, "Variant actions and phase structure in lattice gauge theories,"
Phys. Rev. D 24, 3212 (1981)**: a positive higher-rep plaquette coupling slides the system along the
non-fundamental axis of the mixed-action phase diagram, moving (and, over part of the plane,
strengthening into first order) the bulk transition. For SU(2) their fundamental–adjoint first-order
line ends at a **critical endpoint near the Wilson axis (β_fund ≈ 2.3)** — the same neighborhood as both
the pure-Wilson crossover and pure-2T freezing.

## 4. Can we compute γ_r and show it decreases β_c?

**Direction — yes, analytically.** γ_r^ind is ferromagnetic (c_R>0), so it *lowers* the bare β at which
the effective 2T theory freezes. Established.

**Leading coefficient — computed (`su2_bt_gamma3_vs_betaf.png`).** The single-site correlator
M=⟨φφ†⟩ is fixed by symmetry, not the potential: S_pot is SU(2)-invariant ⇒ the on-site measure is
SU(2)-invariant ⇒ by Schur over the irreducible spin-3 rep, **M = 𝟙/7 (potential-independent**; verified
numerically, diag 0.14286, off-diag <4e-4). The four M's in the plaquette loop give the leading
`γ_{spin-3}^ind = 2κ⁴/7⁴·χ₃`, and the branching χ₃|_{2T}=1⊕3⊕3 (verified: ‖χ₃‖²=5, m(𝟙)=1, m(𝟑)=2)
feeds the 2T-triplet: **γ₃^{2T,ind} = 4κ⁴/7⁴ (leading, small κ)**. This crosses O(1) at **κ ≈ (7⁴/4)^¼ ≈
4.9** — *exactly where the measured β_f begins its descent* (β_f: 2.20 for κ≤3 → 2.00 at κ=4 → 1.60 at
κ=5). So the onset of the freezing-β descent is set, with no free parameters, by where the induced κ⁴
coupling reaches O(1). (The κ⁴ form is small-κ only; at κ=16 it gives γ₃≈109 — nonsense, i.e. deep in
the non-perturbative/frozen regime, §5.)

**Magnitude at our working point + κ-trend — needs measurement** (this is the honest gap, and it is the
*same* question as "does β_c → 2.24?"). Two feasible routes:
- **Plaquette-in-reps ⟨χ_j(U_p)⟩ vs κ** (cheap): add adjoint/spin-3 plaquette-character observables and
  scan κ at fixed β. Growth of ⟨χ_3(U_p)⟩ with κ is the fingerprint of the induced γ₃.
- **Inverse Monte Carlo (Schwinger–Dyson / demon)** on the frozen 2T configs (rigorous): extract the
  effective {γ_r} directly, and track **γ₃(κ)** — whether it saturates to a finite active value or
  becomes an inert constraint as κ→∞ decides the endpoint (§5).

## 5. The κ→∞ endpoint vs 2.24 — CORRECTION to an earlier overstatement

Earlier notes asserted "κ→∞ does **not** reproduce β_c = 2.24." That was overstated (it was anchored on
the ordered *spinodal* ~1.05, not the equal-weight β_c). The honest picture now:

- At **κ=∞**, the frozen Higgs is a pure *constraint* (links ∈ 2T) with **no** β-dependent plaquette
  term beyond Wilson-on-2T → this is exactly the Gustafson–Lamm single-coupling 2T-Wilson theory,
  **β_c(∞) = 2.24(8)**.
- At **finite κ**, the ferromagnetic induced γ_r (§3) add ordering → **β_c(κ) < 2.24**, approaching 2.24
  from below as κ→∞ **iff** the induced terms become inert constraints there.
- Our L=6 measurement: **β_c(κ=16) ≈ 1.85**, i.e. below 2.24 by ~0.4 — *consistent with a finite-κ
  ferromagnetic shift.*

So 2.24 and 1.85 are **not** rivals: 2.24 is the natural κ=∞ anchor; 1.85 is the finite-κ (κ=16) value.
The **open question** is the approach: does β_c(κ) rise toward 2.24 as κ→∞ (and how fast), or does an
*active* γ_r residual survive and hold β_c below 2.24? This is settled by (i) β_c(κ) at more large κ
(κ=10,12 via the same two-branch Maxwell) and (ii) the γ_r(κ) measurement of §4 — plus the L=4/L=8 FSS
of β_c(κ=16) to confirm 1.85 is not a finite-volume mirage.

## 5b. β_c is the FREEZING transition, not deconfinement — and the usable-window cost

Pure 4D SU(2) has **no phase transition**: it confines at all couplings, with an *analytic crossover*
from strong-coupling (lattice) to weak-coupling (scaling) behavior — "weak coupling" is a regime, not a
phase. So the discrete-2T "confined phase" is that **entire SU(2)-like crossover**, one
analytically-connected phase with no internal boundary; the **only** true transition is **freezing** to
the links-pinned (lattice-artifact) phase. Hence:

- **β_c ≈ 1.85 is the freezing (bulk) transition, NOT deconfinement.** On our branches: β<β_c =
  disordered/low-plaq = confined & SU(2)-like; β>β_c = ordered/high-plaq = **frozen** artifact phase.
- **P_2T orders in the FROZEN phase** — so the "P_2T jump" is the freezing order parameter, not a
  center-deconfinement signal. (Earlier "2T center-deconfinement" language in the memory/notes is a
  misnomer; same status as the Gustafson–Lamm 2.24 freeze-out.)
- **Digitization cost:** the induced ferromagnetic coupling *lowers* β_f (2.24→1.85 at κ=16), so the
  frozen phase **encroaches from above**. For 2T the SU(2)-mimicking window was already ~zero (β_f=2.24 ≈
  scaling onset β_s≈2.2); pushing freezing to 1.85 < 2.2 **closes it entirely at κ=16** — the Higgs
  route freezes *before* it can mimic SU(2). If β_c(κ) climbs back to 2.24 as κ→∞ (the non-monotonic
  prediction, §5), a tiny window reopens at large κ. So **usable-window ⇔ β_c(κ)-trend are one question.**
  (Caveat: the effective theory's own scaling onset can shift with the induced couplings, so
  "1.85 < 2.2 ⇒ no window" is the leading read, not airtight.)

## 6. Literature anchors

- **Bhanot & Creutz, PRD 24, 3212 (1981)** — variant SU(2) action; SO(3)/Z₂ first-order lines merge at a
  triple point → single first-order line → critical endpoint near the Wilson axis; **bulk artifacts**.
- **Petcher & Weingarten, PRD 22, 2465 (1980)** — gauge theory *directly* on discrete SU(2) subgroups
  T̄(24)=2T, Ō(48), Ī(120). Each has **exactly two phases** (strong-coupling confined/SU(2)-like +
  weak-coupling frozen) separated by **one first-order freezing transition** — *not* a third phase. The
  freezing β_f **rises** with group order: **2T = 2.24(8), 2O = 3.26(8), 2I = 5.82(8)** (Wilson β=4/g²;
  compiled in Gustafson–Lamm–Lovelace 2312.10285). Since SU(2) scaling onset is β_s ≈ 2.2, **2T freezes
  right at the onset → essentially no usable SU(2) window** (why 2T is crude and its transition strongly
  first-order); 2I's window is wide (2.2→5.82), the "good" discrete SU(2). NB the genuine **three-phase**
  structure (confined/Coulomb/frozen) is the **abelian Z_N** case (N≥5) — U(1) has a Coulomb phase,
  SU(2) does not, so the SU(2) crystal subgroups cannot have it.
- **Fradkin & Shenker, PRD 19, 3682 (1979)** — fixed-length (frozen) Higgs; confinement–Higgs analytic
  connectivity; the framework for "no local order parameter."
- **Gustafson, Lamm, Lovelace, Musk, PRD 106, 114501 (2022)** [2208.12309] — BT as a discrete SU(2)
  approximation; the **freezing transition** whose single-coupling value we call 2.24.
- **Hartung, Jakobs, Jansen, Ostmeyer, Urbach, EPJC 82, 237 (2022)** [2201.09625] — no asymptotically
  dense chain of discrete subgroups for non-U(1) ⇒ subgroup digitizations **must freeze** at weak
  coupling.
- **Alexandru, Bedaque, Harmalkar, Lamm, Lawrence, Warrington, PRD 100, 114501 (2019)** — S(1080)
  gluon-field digitization; freezeout + modified action.
- **Assi & Lamm, PRD 110, 074511 (2024)** [2405.12204] — digitization/subduction; Casimir-scaling
  violation flags subgroup breakdown.

**Novelty.** No prior lattice work *dynamically Higgses* SU(2)→2T; all reach the subgroup by using its
frozen action directly and only *note* the equivalence. Our route realizes 2T as an emergent little
group and watches its freezing transition get renormalized by the induced couplings — the Bhanot–Creutz
+ Petcher–Weingarten framing is the scaffolding; the Higgs realization is the new part.

## 7. Bottom line

The variant→discrete transformation is exact and given by the SU(2)→2T branching matrix (§2). The
induced spin-3 coupling γ₃ is ferromagnetic and *lowers* the freezing β (§3–4) — direction proven,
magnitude to be measured. 2.24 is the κ=∞ anchor; our 1.85 is the κ=16 value below it; the trend
β_c(κ) → 2.24 (or not) is the central open question (§5).
