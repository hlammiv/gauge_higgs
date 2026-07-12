# SU(2) + spin-3 Higgs → 2T (binary tetrahedral): Phase-1 results

Frozen |φ|=1 spin-3 Higgs (rep "6", d=7), D=4, L=6, μ²=0.113,
FC = 0.1287,0.1548,0.1835,0.2399,0.0056,0.1745,0.1130, `GH_FROZEN`, `GH_GUPD=4,1,2`.
Wilson convention S_g = (β/2) Σ (2 − Re Tr U); β = 4/g². Pure-2T deconfinement β_c = 2.24(8) (Gustafson–Lamm).

## Coverage
Full (β,κ) grid: κ ∈ {0,1,2,3,3.5,4,5,6,8,10,12,16}, β = 0.4…2.8 step 0.2, cold+hot (162 (β,κ) points),
run on lenore (κ≤6) + local desktop (high-κ tail) + lenore κ=8 rebalance. Large-κ columns additionally
re-run with a **config-chained β-anneal** (`GH_ANNEAL`) to cure cold-start wrong-well trapping.

## The freezing ridge β_f(κ)

| κ | β_f | source | hysteresis loop (plaq) |
|---|-----|--------|------------------------|
| 0,1,2,3 | 2.20 | grid χ_plaq ridge | — |
| 3.5, 4 | 2.00 | grid | — |
| 5 | 1.60 | grid | — |
| 6 | 1.40 | grid | — |
| 8 | 1.20 | grid | — |
| 10 | 1.00 | anneal (χ_ord peak) | 0.449 |
| 12 | 1.00 | anneal | 0.454 |
| 16 | 1.00 | anneal | 0.454 |

β_f **descends** monotonically from ~2.20 (weak κ) and **flattens at ~1.00 for κ≥10**, where the
transition is **strongly 1st-order** (cold/hot branches separated by ~0.45 in plaquette). This is the
"check-mark": the line both descends *and* strengthens with κ. See `su2_bt_betaf_vs_kappa.png`.

## Statistics / equilibration
- κ≤3: fully equilibrated, τ_int ≈ 0.5–2, 1500–5000 independent samples (heavily over-sampled). No bistability.
- Matter susceptibility χ_link is flat/featureless everywhere — expected (Elitzur / Fradkin–Shenker:
  no local matter order parameter). It is a companion panel only.

## The large-κ MC artifact (found + fixed)
The grid **cold branch** wrong-well-trapped at the near-degenerate transition window at large κ
(single points fell into the disordered well: κ=10 b0.8, κ=12 b1.0, κ=16 b0.8 → plaq≈0.20, breaking
monotonicity). `ntherm=1000` is insufficient there (τ_int spikes to ~45). The fix: `GH_ANNEAL`, a
config-chained β ramp — cold-start deep in the ordered phase, ramp β down carrying the config, so one
branch is tracked adiabatically through the transition. Result: ordered branch is now smooth/monotonic
(no dips), and the ordered vs disordered gap gives a clean hysteresis loop → β_f = 1.00 with χ_ord ≈ 1–2
(vs. the grid's noisy contaminated χ≈4.93). Anneal branch data preserved in `su2_bt_anneal_results.csv`.

## Open question (→ Phase-2)
β_f flattening at **~1.00** for κ≥10 does **not** match the naive "κ→∞ reproduces pure-2T at β_c=2.24"
expectation. Candidate explanations: (i) an **induced-coupling shift** — the frozen spin-3 Higgs induces
effective adjoint/higher-rep plaquette terms that move the bare β; (ii) this plaquette (specific-heat)
transition is not the same object as pure-2T center deconfinement. Resolving this is the next step.

## Reproduce
- `scripts/su2_bt_ridges.py` — grid χ_plaq ridge (flags incomplete/contaminated columns).
- `scripts/su2_bt_anneal.sh` / `su2_bt_anneal_lenore.sh` — the β-anneal (ordered+disordered branches).
- `scripts/su2_bt_anneal_analyze.py` — assembles β_f(κ), writes the CSV + figure.
- `scripts/su2_bt_tauint.py` — τ_int + hot==cold equilibration gate.
