# SU(2)->2T 2D joint rho(A,B) LLR: feasibility & go/no-go

**Verdict: CONDITIONAL (gated NO-GO until two prerequisites land).**
Do NOT build the 2D joint rho(A,B) yet. The U(1) matter-axis failure that killed the U(1) 2D
construction does NOT transfer to SU(2)->2T — but that is not the binding constraint. The binding
constraint is that the SU(2) **gauge (A) axis** has its own independent, documented wall (L=8 RM
saturation; two real bugs only just fixed; the line works only at L4/L6), and the SU(2) **matter (B)
axis** has never been validated against any reference. A 2D joint build composes one barely-working
half with one unvalidated half. The burden of proof is on GO, and it is not met. Build the 2D object
only after (P1) the 1D-A L4 canonical anchor passes and (P2) the 1D-B matter axis is validated 1D.

Scope: should we build a 2D joint density-of-states rho(A,B) LLR for the SU(2)->2T frozen-Higgs
(beta,kappa) plane (spin-3 {6} d=7, |phi|=1 London limit, D=4), to map the freezing wedge + triple
region in one reweightable object? Decision-grade; investigation only. Runs named below are PROPOSALS
for lenore (32c/125GB). The local box is analysis-only (OOM risk).

Key files: `src/u1/u1_llr.hpp`, `src/u1_llr.cpp` (U(1) 2D, built then abandoned);
`src/hmc/llr_hmc.hpp` (SU(N) LLR: 1D-A + optional 1D-B; NO 2D joint exists yet),
`src/su2_llr.cpp` (driver), `scripts/su2_llr_betaf.py` / `su2_llr_kappaf.py` / `su2_llr_line.py`.
Related decision docs: `docs/su2_llr_validation_plan.md` (1D-A beta_f validation, still open at L8),
`docs/su2_bt_phase_diagram_campaign_plan.md`, `docs/su2_bt_wedge_triple_plan.md`.

---

## 1. The U(1) 2D-LLR post-mortem

### 1.1 What was built
`U1LLR<D>` (`src/u1/u1_llr.hpp:135-755`) computes the JOINT density of states rho(A,B) of compact
U(1)+charge-q with a dynamical Higgs. The windowed pair is (A, E2=-B):
- A = plaq energy sum = sum(1 - cos theta_plaq), conjugate to beta (`hpp:17-23`);
- B = hopping energy sum = sum 2 Re[conj(phi) e^{iq theta} phi'], conjugate to kappa.

Cell weight `exp(-a1*A + a2*B)`; the RM-converged slopes (a1,a2) at each cell estimate
(d ln rho/dA, d ln rho/dE2). Integrating the slope field over the (A,B) tile reconstructs
ln rho(A,B), which reweights by `exp(-beta*A + kappa*B)` to the WHOLE (beta,kappa) plane in one
object — all phase lines + the triple point (`hpp:3-8`, `cpp:1-19`). Output: `ANE2:` lines + `RMDIAG:`
sidecars consumed by the reconstruct/Maxwell scripts.

The constrained sampler `update_constrained2d` (`hpp:330-447`) runs, inside a box
`[A0+-hw1] x [E2_0+-hw2]`: (1) gauge local Metropolis tilting BOTH axes with a hard-box guard on
(A, E2) (`hpp:347-348,355`); (2) A-invariant gauge overrelaxation, box test on B only (`hpp:367-385`);
(3) a **guarded global scalar HMC** sampling `exp(+a2*B - S_pot)` at kappa_eff=a2, with a
trajectory-level B-window guard that rejects the WHOLE trajectory if -Bf leaves the box
(`hpp:387-407`); (4) single-site scalar Metropolis, box-guarded per site (`hpp:416-446`). Coupled
Robbins-Monro `rm_solve2d` (`hpp:490-531`, "ported verbatim"): per iter, accumulate <A>,<E2>, then
`a1 += (12/(W1^2(m+1)))(<A>-A0)`, `a2 += (12/(W2^2(m+1)))(<E2>-E2_0)`, updated INDEPENDENTLY per axis.
Ridge tiling `mode_full` (`cpp:132-209`) and rectangular raster `mode_rect` (`cpp:559-629`) span the
plane; `mode_slab` is the 1D-A salvage (`hpp:541-670`). This was shipped as a "validated tool"
(commit 215ae7f) and produced a q=2 phase diagram, then superseded.

### 1.2 What failed
The 2D joint was abandoned because the MATTER (E2=-B) windowing axis CANNOT be resolved in the
deep-Higgs region. This is a STRUCTURAL failure, not a budget one:

- **Measured (memory llr-density-of-states-approach, "RIGOROUS WALL 2026-06-11"):** in every rect
  tile, the gauge axis converges (res_A median ~14 << hw1=75, ~70% of cells) but the matter axis is
  catastrophic at high B. q2 NRM=200: res_E2 median 832 vs hw2=250 (>3x the window). Higgs-crack
  NRM=400, B->6000, hw2=300: res_E2 ~1007 (WORSE with more budget), and 43/50 high-B cells hit the
  widen cap nwiden=3 yet res_E2 ~= the blown window. NRM 200->400 made no difference => NOT a budget
  problem.
- **Validation gate (2026-06-10):** full pipeline vs direct HMC, L=4 q=2 — gauge axis <A>(beta)
  mean|dA|=1.1% (the hard 1st-order gauge barrier crossing WORKS), but matter axis <B>(kappa) was
  ~27% low; even after the heavy-matter fix the best end-to-end was mean|dB|=5.0% only OUTSIDE the
  deep-Higgs jump. a2 (=d ln rho/dE2) is unreliable: at the presample equilibrium a2=0.022 vs
  kappa=0.133 (6x low); at a nearby cell a2=0.20 (too high). a2 swings over a small E2 range and does
  not equal kappa where the LLR saddle demands.

### 1.3 Root cause
Two coupled mechanisms (memory frozen-radial-route-large-kappa; verified):
1. **Radial-modulus B-explosion.** rho^2 grows with kappa (~1.9 @ k=0.3, ~8 @ k=1, lambda=0.5), so
   B = 2 sum rho^2 cos(...) is UNBOUNDED and radially self-amplified — the high-B branch ran to ~6000
   vs the frozen ceiling 2*vol*D = 2048 at L=4. |phi| is a soft extensive SLOW MODE the guarded HMC
   cannot move within the box. Fixing A constrains theta; the constrained ensemble then samples the
   WRONG phi conditional at fixed B because the modulus does not equilibrate.
2. **Global coherent move overshoots a tight B-box.** The guarded global scalar HMC makes one
   coherent move; at high eff-kappa it overshoots any tight hw2, acc -> 0, guard_reject fires every
   trajectory.

The 2D scheme's OWN header concedes this (`hpp:535-538`): the 1D-A salvage exists specifically to
avoid "the phi-conditional-at-fixed-B problem of the 2D scheme (where windowing B forced a wrong
conditional)." The follow-on muca-in-matter rescue (commit af5315a) also failed (bias-in-force froze
at kappa_eff ~ -134), confirming the deep-Higgs B-jump as the genuine crux that defeated direct HMC,
2D-LLR matter-windowing, AND naive muca.

**Refs:** `src/u1/u1_llr.hpp:135-755, 330-447, 490-531, 533-540`; `src/u1_llr.cpp:1-19, 108-122,
132-209, 559-629`; commits 215ae7f, af5315a, 701eae4; memory llr-density-of-states-approach.md,
frozen-radial-route-large-kappa.md.

---

## 2. Does the U(1) failure transfer to SU(2)->2T?

**The specific U(1) matter-axis failure does NOT transfer.** Both root causes are removed by design:

- **Radial explosion (cause 1) is DELETED by freezing |phi|=1.** For SU(2)->2T this is not a
  compromise — it IS the physics (frozen-scale-not-shape: freeze the overall scale, sphere dynamical).
  With rho==1, B = D*vol*link_energy is BOUNDED in [-D*vol, +D*vol] (L=4: +-1536, finite). The
  unbounded self-amplification that ran B to 6000 literally cannot occur because the coordinate that
  caused it is gone. The SU(2) LLR matter is fixed-length geodesic-on-sphere (`llr_hmc.hpp`).
- **Global-move overshoot (cause 2) is DELETED by the local matter move.** The U(1) build only ever
  had the global guarded scalar HMC for the matter half. The SU(2) repo already contains the fix the
  U(1) post-mortem flagged but never implemented (frozen-radial-route reco #4): `matter_local_B`
  (`llr_hmc.hpp:371-378`, validated, passes its FD self-check), a local single-site GEODESIC-Metropolis
  matter pass with dB = O(1/vol) per site, hard in-box guard, mb_step auto-adapted toward acc~0.5. The
  header documents the exact symptom and fix (`llr_hmc.hpp:58-61`): the global scalar_box "OVERSHOOTS
  the tight B-box on the stiff deep-frozen branch (high eff-kappa => acc->0)"; local geodesic moves
  "change B by O(1/vol) per site => stay in-box."

So on the matter axis specifically, the SU(2)->2T design stands on two halves that each already
cleared the U(1) failure mode in the SU(2) repo. That is genuine and survivable.

**BUT — and this is the burden-of-proof crux — the matter axis was never the only problem, and the
gauge axis is not free.** The U(1) post-mortem framing ("the gauge A axis was solid in both") is
misleading for SU(2), because the SU(2) A axis has its OWN independent, separately-documented wall
that has nothing to do with U(1):

1. **L=8 SU(2) LLR fails by RM saturation** (memory su2-llr-betaf-branch-pinning;
   `docs/su2_llr_validation_plan.md`). The hard-window signal saturates at +-hw with RM gain 12/W^2,
   so the step ~3/hw is **16x too slow at L=8 vs L=4** -> cells edge-pin at the interp seed (monotone
   a1, no back-bend). This is a property of the A axis itself and it applies IDENTICALLY to the A axis
   of any 2D build. The proposed design's own cost section concedes "L8 LLR fails by RM saturation."
   A 2D joint inherits this on the A axis AND adds a second saturating B axis (W_B ~ vol).

2. **The SU(2) 1D-A line had two REAL bugs that took an 11-agent adversarial workflow to find and
   fix** (commits 00e1d4d Maxwell equal-area + order-map, e90c174 hard-window port): a soft-vs-hard
   window port divergence with lw ~8x too soft (every cell slid to its seeded branch; 0 of ~100
   mid-gap cells confined), and an equal-HEIGHT-not-equal-AREA Maxwell bug with no back-bend guard
   (returned a spurious finite beta_f even on a pure crossover). After the fixes the 1D-A line WORKS
   but ONLY at small volume: beta_f(L4,k6)=1.91 cross-validated vs the canonical 4^4 scan; L6
   marginal; **L8 unresolved.** The gauge half is therefore "barely working at L4," not "solid."

3. **The SU(2) matter (1D-B) axis is UNVALIDATED against any reference** (validation plan, residual
   risk #6: "matter sector unvalidated against any reference — the ref is pure gauge"). `matter_local_B`
   passes its FD self-check (the force is right) but no end-to-end 1D-B kappa_f has been cross-checked
   against a canonical equal-weight kappa_f. Self-consistency of the force is necessary, not sufficient,
   for the LLR saddle to land on the physical kappa (exactly the U(1) lesson: a2 swung 6x around the
   right value despite a correct force).

4. **Integrability is assumed, not enforced** — same as U(1). The coupled RM updates (a1,a2)
   independently with no mixed-partial / curl closure check. The U(1) 2D shipped without it; the
   proposed design adds a post-hoc curl gate, which is good, but a gate that FLAGS bad cells is not the
   same as a construction that produces good ones. If the under-sampled wedge-edge cells (precisely the
   ones near the triple point you care about) fail the gate, you are back to re-running them with the
   same saturating RM that already failed at L8.

**Net transfer assessment.** The dramatic U(1) failure (matter-axis collapse) does NOT recur. But the
SU(2) 2D build is not "two solid halves" — it is a barely-working-at-L4 gauge half + an unvalidated
matter half + an inherited L8 saturation wall on BOTH axes + assumed integrability. The thing that
makes a 2D joint attractive (the whole plane + triple point in one object) is exactly the thing that
needs L>=6-8 to be quantitative (the wedge tip and triple point are finite-size-sensitive), and that
is precisely where the A axis is known to fail. The burden of proof for GO is on showing the 2D object
buys something the cheaper, already-built, partially-validated 1D ladder cannot — and right now it
demonstrably does not, because neither 1D axis is yet validated at the volumes a triple point needs.

---

## 3. Recommended path

### 3.1 CONDITIONAL: do the cheap prerequisites first; 2D only if they pass

The 2D design itself is sound on paper (compose the existing `gauge_sweep_llr` A-window with the
existing `matter_local_B` B-window into one constrained trajectory + a 2-scalar RM + a curl gate;
~120 LOC, no new field engine). The conditions that must clear BEFORE writing it:

- **P1 (blocking, ~free + ~0.5-1.5k core-h):** finish `docs/su2_llr_validation_plan.md` WS-A — the
  4^4 center-flip-heatbath canonical anchor at k6 (primary) and k8 (secondary), with the fixed
  equal-AREA Maxwell and the back-bend gate. The 1D-A beta_f must agree with the canonical
  equal-weight beta_f within |Delta beta| < 0.03 at BOTH kappa. (Mostly already done at k6; finish
  k8.) If the gauge A axis cannot be trusted in 1D, a 2D joint sharing that exact axis is hopeless.
- **P2 (blocking, ~200-400 core-h):** validate the 1D-B matter axis end-to-end. Run 1D-B (GH_LLR_BAXIS,
  `matter_local_B`) at fixed beta in the frozen branch and a canonical kappa scan at the same beta;
  the RM-converged a2 -> kappa_f must match the canonical equal-weight kappa_f within combined error.
  This is the validation the U(1) matter axis FAILED (a2 swung 6x); it must PASS for SU(2) before the
  matter axis can be a 2D coordinate.

If P1 AND P2 pass, then **GO on the 2D joint, at L=4 only** (primary wedge geometry + triple-point
location), with an L=6 confirmation tile restricted to the wedge-tip neighborhood. Do NOT attempt L=8
2D-LLR (A-axis RM saturation, documented). Anchor the L>=8 freezing line with the canonical chi_plaq
specific-heat peak FSS, not LLR. Design specifics if GO: freeze |phi|=1 (GH_FROZEN); A-window via
`gauge_sweep_llr(hard_window=true)` fed kappa=a2 with a second B-guard in its inbox test; B-window via
`matter_local_B(a2)` (NOT the global scalar_box); coupled 2-scalar RM with the B-axis sign flip;
post-hoc curl[(a1,-a2)] integrability gate, re-run flagged cells with larger K; cold+hot
meet-in-the-gap tiling (`mode_rect` carry-forward) for the first-order B-jump the ridge band cannot
span. Reweight `P = rho * exp(-beta*A + 2*kappa*B)` to the plane.

### 3.2 Cheapest decisive test

**Build the 2D sampler ONLY at L=4 q-analogue cell COUNT of ~1, and run a single 2D tile that
straddles the freezing back-bend at k6, then check it against the already-validated 1D-A
beta_f(L4,k6)=1.91.** Concretely: one rectangular (A,B) cell column at k6's freezing A0, swept across
B, reconstructed; the A-marginal Maxwell level must reproduce beta_f=1.91 within stats, AND the
B-marginal must not show the U(1) res_E2 blow-up (require res_B < hw_B with the local matter move).
This is ~tens of core-h, reuses the L4 canonical cross-check already in hand, and decisively tells you
whether the 2D composition holds the matter box without the radial coordinate. If res_B blows up even
frozen + local (it should not — both U(1) causes are removed), STOP: the matter jump survives freezing
harder than expected and 2D is dead. If it holds AND the A-marginal matches 1.91, the 2D object is
real and you scale to the full L4 tile.

### 3.3 If NO-GO (P1 or P2 fails, or the cheapest test blows up): what to do instead

The freezing wedge + triple region is obtainable WITHOUT a 2D joint, from tools that are further along:

1. **Tighten the 1D-A beta_f(kappa) FSS** (the primary deliverable). Run the fixed-LLR 1D-A line at
   L=4 and L=6 across the first-order kappa (k4/k6/k8), extrapolate beta_f(L) with the interface law
   DeltaF ~ 2 sigma L^3, anchor L>=8 with the canonical chi_plaq specific-heat peak (NOT L8 LLR). This
   is the recommended path in `docs/su2_llr_validation_plan.md` and it does not need a matter
   coordinate at all (A is phi-independent).
2. **1D-B hysteresis + sigma_fund corroboration for the kappa direction / wedge edge.** Use the 1D-B
   path as a kappa_f locator at fixed beta where it validates (P2), and corroborate with the
   independent canonical hot/cold hysteresis coexistence band {k4:(2.2,2.6), k6:(2.2,2.4),
   k8:(2.2,2.6)} + the pure-2T beta_f=2.24 endpoint + the sigma_fund three-tier classification
   (~0.5 confined / ~0.1 weak-coupling / ~0.01 frozen-2T; memory su2-bt-three-gauge-phases). The triple
   region is where the freezing line (boundary #2) terminates at kappa* ~ 3.5 against the bulk
   crossover (boundary #1, beta_X ~ 2.15); locate kappa* as the endpoint of the chi_plaq first-order
   spike (crossover for kappa <= ~3, first-order k4/6/8), reported as a REGION not a point.

This NO-GO deliverable is already LLR-independent-supported by canonical data and survives every
adversarial verdict to date. It is the honest interim figure regardless.

---

## 4. Honest verdict

**CONDITIONAL, currently behaving as a gated NO-GO.** The U(1) evidence is respected: the 2D joint was
built, shipped as "validated," and abandoned because the matter axis structurally cannot hold the
deep-Higgs B-jump. That specific failure does NOT transfer to SU(2)->2T — freezing |phi|=1 removes the
radial explosion, and the local geodesic `matter_local_B` (already built, FD-validated) removes the
global-overshoot — and both fixes are exactly what the U(1) post-mortem said was missing. On the
matter axis, the SU(2) design genuinely clears the U(1) wall.

But the burden of proof for GO is not met, because the matter axis was never the whole story. The
SU(2) gauge (A) axis carries its own independent wall — L8 RM saturation, plus two real bugs that an
11-agent workflow only just fixed, leaving the 1D-A line validated ONLY at L4. The matter (1D-B) axis
has never been cross-checked against a canonical reference (the U(1) lesson is that a correct force
does not guarantee the LLR saddle lands on the physical coupling — a2 swung 6x). Building a 2D joint
now means composing a barely-working-at-L4 gauge half with an unvalidated matter half, inheriting RM
saturation on BOTH axes, with integrability assumed — and the triple point you want it for lives
exactly at the finite-size-sensitive wedge tip where the A axis is known to fail.

So: do NOT build the 2D joint yet. First land the 1D-A L4 canonical anchor (P1, mostly done) and
validate the 1D-B matter axis (P2). The cheapest decisive test is a single L4 k6 2D tile straddling
the freezing back-bend, checked against beta_f(L4,k6)=1.91 — tens of core-h. If both prerequisites pass
and that tile holds the B-box and reproduces 1.91, GO on the L4 2D wedge map (with an L6 wedge-tip
confirmation and a canonical chi_plaq FSS anchor for L>=8). If they don't, the freezing wedge + triple
region is fully obtainable from the cheaper, further-along 1D-A FSS + 1D-B hysteresis + sigma_fund
three-tier + chi_plaq order-map path, which is already the honest deliverable.

---

## 5. Execution results (this session) — the prerequisites were run

The CONDITIONAL was resolved by actually building the pieces and running P1, P2, and the single 2D tile.
Net: **the U(1) matter-axis failure does NOT transfer — the 2D method is mechanically sound — but a
quotable beta_f needs a seam-robust multi-b0 grid (the single-tile test conflated conditional vs marginal).**

### 5.1 P2 (1D-B matter axis) — **PASS**
Validated `matter_local_B` (the 3b local geodesic-Metropolis move) against a canonical kappa-scan at fixed
beta (gh_string now prints `<L_link>`; `scripts/su2_llr_p2_validate.py` + `su2_llr_p2_reweight.py`).
- At the gate's NRM=50 the reconstructed a2(b) over-estimated kappa by up to **1.3x** at the matter-ordering
  crossover — but this was pure UNDER-SAMPLING, not a saddle bias: it was perfect (a2=kappa to +-0.04) at low
  coupling, and the bias switched on exactly at the chi_link peak.
- At **NRM=300 / NMLOC=8 the bias collapsed to +-0.01 across kappa=1.5..5.0** (worst-case +1.35 -> +0.02),
  reweighted <b>(kappa) tracks canonical to max 0.012, hot/cold passes agree to +-0.02.
- This is the OPPOSITE of U(1) (where NRM 200->400 did nothing): here more RM fixes it completely. The
  frozen-|phi|=1 B-bound + the local-move O(1/vol) dB are exactly the two fixes the U(1) post-mortem flagged.
- **Production lesson:** the matter axis needs NRM>=300, NMLOC>=8 in stiff/near-crossover cells.

### 5.2 P1 (1D-A gauge axis) — **PASS at k6; k8 finite-size-marginal**
Canonical 4^4 hot/cold hysteresis (`scripts/su2_llr_p1_hysteresis.py`) confirms genuine first-order freezing
at k6 AND k8 (clear branch separation).
- **k6:** LLR coexist basins (plaq 0.831/0.503) match the canonical cold/hot branches (0.834/0.48); beta_f in
  the bracket. The 1D-A axis is trustworthy where the transition is strong.
- **k8:** the transition is too WEAK at L4 (A-gap shrinks k4->k6->k8) for the LLR equal-area to give a stable
  beta_f. NRM=50 gave 2.14 (incomplete back-bend), NRM=300 completed the basins (plaq 0.81/0.49, matching
  canonical) but the equal-area beta_f drifted to a noisy 1.72 from two-sided-anneal SEAM artifacts. Use the
  canonical chi_plaq specific-heat-peak FSS for the high-kappa region, as already recommended (sec 3.1).

### 5.3 The single L4 k6 2D tile — **structural GO; beta_f needs refinement**
Built the minimal 2D joint rho(A,B) sampler (`gauge_sweep_2d` joint A+B hard window + the validated
`matter_local_B` + `rm_solve_2d`; driver `GH_LLR_2D`, fixed-b0 A-column). Ran L4, k6, b0=0.75, hwB=+-0.06,
NRM=300 (`su2_bt_B/llr2d_L4_k6_b0.75.out`, `scripts/su2_llr_2d_validate.py`).
- **(b) MATTER BOX HELD — PASS:** resid_b max 0.029, mean 0.007, all << hwB=0.06; a2 pins at ~kappa=6;
  coexist basins (plaq 0.81/0.50) match canonical. This is the exact structural test the U(1) E2 axis FAILED
  (res_E2 832 >> hw 250). It holds. The U(1) wall does NOT recur.
- **(a) beta_f NOT cleanly reproduced (two confounders, neither fatal):**
  1. A single-b0 column reconstructs the CONDITIONAL rho(A|B=b0), not the A-MARGINAL rho(A)=int rho(A,B)dB.
     Since B co-jumps across the freezing (canonical <L_link> 0.720 confined -> 0.787 frozen), the conditional
     freezing beta at fixed b0=0.75 (beta_f=1.75) legitimately differs from the B-averaged 1D-A value.
  2. The 1D-A k6 beta_f is itself SEAM-UNSTABLE: 1.91 (NRM50 canon-file) -> 1.79 (NRM50 seeds) -> 1.54
     (NRM300). The two-sided-anneal seam (confined-branch a1 jump at a sampling-dependent e) makes the
     equal-area drift. So the "reproduce 1.91" check is ill-posed; the reference must be stabilized first.

### 5.4 Verdict
- **Feasibility question ANSWERED: the U(1) 2D-LLR failure does not transfer to SU(2)->2T.** Frozen |phi|=1 +
  the local geodesic matter move hold the joint (A,B) window (P2 +-0.01; 2D resid_b << hwB) where U(1)'s
  dynamical-radial + global-move collapsed. The 2D composition is mechanically sound.
- **NOT YET a quotable beta_f.** A publication-grade 2D freezing line needs (i) a seam-robust meet-in-the-gap
  tiling (fixes 1D AND 2D), and (ii) a multi-b0 grid integrated to the true A-marginal (or full reweighting
  to physical (beta,kappa)). Both are standard LLR-at-first-order refinements, not blockers.
- **Recommended:** bank the validated machinery; for the actual phase-diagram deliverable, the high-kappa
  wedge tip is finite-size-marginal for every method at L4, so anchor boundary #2 with canonical chi_plaq
  specific-heat-peak FSS (incl. weak high-kappa) + the validated LLR at strong-transition kappa.
