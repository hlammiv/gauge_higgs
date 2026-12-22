# Matching continuous gauge + Higgs at large κ to the discrete-subgroup Wilson theory

## Context

**Goal.** Show that Wilson G gauge theory plus a Higgs, at large κ, becomes H Wilson gauge theory, and match the two quantitatively: U(1)→Z_q, SU(2)→2T/2I, then SU(3)→Σ(1080).

**Why it stalled.** Two problems were known: the first-order freezing line does not tunnel, and the scaling or Coulomb-like region is hard to tell from the frozen one. This survey found a third that probably matters more: **at large κ the SU(2) runs were probably not in the 2T theory.**

### Main finding: the SU(2) "ordered" phase looks like U(1), not 2T

The runs fixed only |φ|=1, on a complex 7-vector. That sphere holds many gauge orbits, and only one has stabilizer 2T. Fradkin–Shenker's κ→∞ limit gives pure H only if φ stays on a single orbit. Charge-q U(1) satisfies this automatically; spin-3 does not.

| Check on existing data | U(1) stabilizer predicts | 2T predicts | Measured, "ordered" branch |
|---|---|---|---|
| Plaquette at β=0.4, κ=16 | β/2 = 0.20 | β/4 = 0.10 | **0.195** (disordered branch: 0.099) |
| Peak or spinodal at large κ | 1.011 | not at 1.0 | **≈1.0** for κ=10, 12, 16 |
| Plaquette at β=1.8, κ=16 | ≈0.85 | ≈0.98 if frozen | **0.843** |
| Quadratic modes per site (from L_link), κ=8, β=1.1 | 19 | 22 | **≈20** (disordered: ≈24) |

- **Cause.** Your paper shows real j=3 has two independent quartics, so at |φ|=1 the potential is one number: V = const + f₂V₂. V₂=0 at 2T and 0.19 on the U(1) orbit (φ ∝ m=0). The runs had f₂ ≈ 0.25, a barrier of only 0.05 per site. The U(1) orbit gains about 1.5 ln κ per site in entropy, so a fixed potential loses as κ grows. My saddle-point estimate at β=0 puts the crossover between κ=8 and 16; β>0 favours U(1) further.
- **Consequence.** The β_c values 1.0, 1.5, 1.85 and 2.27 all need re-reading, probably as a 2T-confined ↔ U(1) transition. The L=6, 8, 10 agreement at 1.53 can be correct and still be the wrong transition.
- **2T group ID is not evidence.** The same link histogram appears on both branches, and the uniform 1/24 weights follow from the alignment's leftover 2T freedom.
- **Status: strong, not proven.** Orbit shape was never measured. Stage 0 tests it. A third branch (κ=5 cold start, plaquette 0.91–0.94) is unexplained.

### What theory says should happen

Integrating out link fluctuations around H at leading order gives

  β_c(κ) ≈ β_H [1 + C_F·dim G / (κ·C₂(σ))], so β_c approaches β_H **from above**.

| Case | Coefficient of 1/κ | Pure-H β_f (literature) |
|---|---|---|
| U(1), charge q | 1/q² | 0.4407, 0.670, 0.881 (q=2, 3, 4; exact) |
| 2T, j=3 | 0.188 | 2.24(8), 2.25(5) |
| 2I, j=6 | 0.054 | 5.82(8), 5.85(5) |
| Σ(1080), (6,0) | 0.59 | 3.935(5) |

q=2 data already agrees: it extrapolates to 0.441 with slope 0.119, against 0.110 predicted. For 2T the shift is only 2% at κ=8, so **κ ≈ 2–10 is enough**, subject to staying in the Higgs phase.

## What worked and what did not

| Worked, keep | Failed, do not repeat |
|---|---|
| Frozen U(1) heatbath + overrelaxation + Z_q link moves | HMC, or tempering in β alone, across a strong first-order line |
| χ_plaq peak (U(1) bulk line); photon-mass ratio from cold starts | Hot/cold midpoints as β_c (q=3, 4 windows were truncated) |
| Multicanonical in the plaquette action: L-independent β_c at L=6, 8, 10 | Two-sided LLR without replica exchange (history dependent) |
| σ₁ for deep-Higgs Z_q confinement | ⟨cos⟩, L_link or ρ_M as phase labels |
| τ_int tooling, creutz_jack, finite-subgroup generators | Unitary-gauge link histogram as group ID |

U(1) status: q=2 is a success at one volume. q=3 and 4 need untruncated scans. For q≥5 the intermediate Coulomb arm is seen; the order of its upper edge is open.

## Literature that shapes the plan

- **No prior simulation found** of SU(2)→2T/2O/2I or SU(3)→Σ via a Higgs. The closest is G₂→SU(3) (1102.1900).
- **β_f targets are soft:** they come from hysteresis or small lattices (1906.11213, 2201.09625, 2611.08161). No volume-scaled equal-weight value was found for any nonabelian H.
- **Best β_c locator:** the constrained mixed-phase ensemble (2506.15509). Cross-check: replica-exchange LLR (2311.10243, 2409.19426).
- **Matching:** group-space decimation (2005.14221) gives the same rescaling and the induced higher characters.
- **SU(3) limit:** every Σ group freezes at β ≤ 3.94, but scaling starts near 6. Plain Wilson can match Σ(1080) but cannot reach SU(3) scaling; that needs the β₁<0 term. Benchmark: T_c√t₀ = 0.2489(11) (1906.11213).

## Steps

### Stage 0. Test the diagnosis (existing code, small)
1. Commit the current uncommitted source on its branch, so results are traceable.
2. Add a shape observable: V₂ of φ_x averaged with its parallel-transported neighbours, on every branch. Files: `src/measure/observables.hpp`, `src/gh_string.cpp`.
3. Run L=4 and 6, κ=5, 8, 12, β=0.4–2.4 uniform, cold and hot, with (a) the old potential and (b) f₂ = 10κ.
4. **Gate.** Supported if the low-β ordered branch has V₂ near 0.19 in (a) and disappears in (b). If V₂≈0 in (a), the diagnosis is wrong: stop and rethink.

### Stage 1. Orbit-locked code, `src/orbit_gauge.cpp`
1. Take φ_x = D(g_x)φ₀ and go to unitary gauge. φ disappears, leaving a links-only model:
   S = β Σ_p(1 − Re Tr U_p/N) − 2κ Σ_links W(U), with W(U) = Re φ₀†D(U)φ₀.
   For 2T, W is a cubic polynomial in the rotation matrix, so no HMC and no 7×7 matrices.
2. Updates: multi-hit Metropolis plus H-element jumps U→hU, which cost no hopping energy. Checkerboard threads, following `src/u1/u1_frozen.hpp`.
3. Reuse `gens_2T/2I/Sigma1080` and `close_group` (`src/rep/finite_subgroups.hpp`), `singlet_vev`, `src/core/rng.hpp`, `src/measure/autocorr.hpp`, `creutz_jack.hpp`.
4. Tests: W(hU)=W(U); κ=0 reproduces SU(2); β=0 matches the exact one-link integral; quadratic-mode count is 12 per site (links only); agreement with the Stage 0 code at large f₂.
5. Benchmark ms/sweep and peak memory at L=8, 12, 16. **All later costs are set from this.**

### Stage 2. Calibrate the β_c locator on U(1), where the answer is exact
1. Implement the mixed-phase ensemble and multicanonical-in-A as one method for both codes.
2. q=2, 3, 4 at κ=1.5, 2, 3, 5, 8 and L=8, 12, 16, scanning until both branches flip.
3. Fit β_c = β_∞(1 + c/κ + d/κ²) with β_∞ and c free.
4. **Gate:** β_∞ within 1% and 2σ of 0.4407, 0.670 and 0.881, and the two locators agree. Do not start SU(2) production until this passes.

### Stage 3. SU(2)→2T, blind
1. Map κ=1–12 with uniform β=1–4, to find where the Higgs line starts. Never window around 2.24.
2. Measure β_c at 5–6 κ values on that line at L=6, 8, 12, with the calibrated locator.
3. Label phases by three independent checks: V₂ (potential runs), the strong-coupling slope (β/4 finite H, β/2 U(1)), and the mode count.
4. Extrapolate with c free, then **commit the number and error before any pure-2T run.**

### Stage 4. Restore the potential
Real j=3 field, V = f₂V₂ with f₂ = rκ, r = 3, 10, 30, at two κ values. Show β_c(r) converges to the locked value. This demonstrates that the potential selects 2T, and gives the minimum r. The real field also removes the spurious global-U(1) Goldstone.

### Stage 5. Unblind and match
1. Run pure 2T with the **same** locator, volumes and statistics.
2. Compare β_c(∞) with that and with 2.24(8).
3. At β_H = β/[1 + c/κ], compare plaquette, Wilson loops and Creutz ratios on the confined side. Differences should fall as 1/κ. Any remainder measures the induced higher characters.
4. Do the same for U(1) q=2, 3, 4.

**This is the first paper:** exact U(1) calibration, 2T freezing recovered from above, and measured matching.

### Stage 6. SU(2)→2I: scaling window versus frozen phase
1. Repeat Stages 3–5 with j=6. Use couplings where 2I is the **global** minimum; your paper finds it only metastable for 15% of admissible couplings.
2. Between β≈2.2 and 5.8, compare σ and t₀ with pure SU(2) at matched coupling. **A scaling region has √(t₀σ) constant and matching SU(2)**; in the frozen phase σ vanishes and the plaquette sticks near 1.

### Stage 7. SU(3)→Σ(1080)
1. Locked (6,0), 28-dimensional: find β_c(κ) and compare with 3.935(5).
2. For the potential version, choose couplings from your paper's (6,0) vacuum map. That irrep also has a Σ(72×3) singlet, and Σ(1080) is only metastable for 27% of admissible couplings.
3. Add the β₁<0 term and test T_c√t₀ against 0.2489(11). Plan this in detail after Stage 6.

## Compute without running out of memory

| Machine | State today | Use | Hard cap |
|---|---|---|---|
| lenore | load 10, 58 GB available, 59 GB disk | all production | 16 threads, 16 GB total, `nice 10` |
| loranne | 4 slow cores, 2.2 GB available | small U(1) L=8 jobs, analysis | 2 threads, 1 GB |
| this desktop | 7 GB available, **disk 95% full** | editing, builds, plots | no production Monte Carlo |

- **Lattice memory is not the problem.** SU(2) links at 16⁴ take about 8 MB. The recorded crash was agents, Monte Carlo and desktop apps together. No multi-agent workflows while anything runs here.
- **One queue script**, `scripts/campaign_queue.sh`, single instance by lock file. It starts a job only if lenore's load is below 26 and at least 20 GB is free, and runs each under `systemd-run --user --scope -p MemoryMax=1G` (fall back to `ulimit -v`).
- **Many 1–2 thread jobs** for scans; 4 threads only for L≥16.
- **Checkpoint** every ~15 minutes and resume. Write binned series, not configurations: 5 GB disk budget per stage.
- **Ask before each stage**, giving job count, threads and hours from the benchmark.
- Source goes to lenore with the existing rsync excludes, so `literature/` never leaves this machine.

## Order and stopping rules

Stage 0 → 1 → 2 → 3 → 4 → 5, then 6, then 7. Stage 1 coding can overlap Stage 0 runs.

- Stage 2 fails: fix the locator, do not move on.
- Stage 3 gives β_c(∞) clearly below 2.24 in the *locked* model: the 1/κ argument or the code is wrong. Recheck against β=0 and κ=0 limits before any more running.
- The two locators disagree by more than 2σ: add replica-exchange LLR at one κ as referee.

## Housekeeping on approval
- Add a correction banner to `docs/su2_bt_2T_freezing_writeup.md` and `docs/su2_bt_variant_action_to_2T.md`, and update the memory notes, after Stage 0 confirms.
- Save this plan as `docs/matching_campaign_plan.md`.
- One slip to report: a survey helper ran a plotting script and overwrote the untracked `u1f_xq_screening.png` with a version from current data. No data was changed.

## Verification
- `make test` passes, plus the new Stage 1 tests.
- Stage 0 table regenerated from raw output by one script, with τ_int errors.
- Stage 2 recovers the three exact U(1) values.
- The Stage 3 result has a commit dated before the first pure-2T run.
- `MemoryMax` tested with a deliberately oversized dummy job on lenore before production.
