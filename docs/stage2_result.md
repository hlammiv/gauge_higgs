# Stage 2 result: U(1)+charge-q Higgs -> Z_q calibration (2026-12-22)

**Gate, fixed before the kappa=12, 20 points existed:** quadratic fit in 1/kappa to all kappa>=2 at 12^3x24; every charge within
1% and 2 sigma of the exact Z_q value; two locators agree. **Outcome: NOT passed, because of q=3 (3.8 sigma).** No SU(2) run was started.

| q | pre-set fit | exact | diff | pull |
|---|---|---|---|---|
| 2 | 0.44081(9) | 0.44069 | +0.029% | +1.5 |
| 3 | 0.67026(6) | 0.67004 | +0.034% | **+3.8** |
| 4 | 0.88145(12) | 0.88137 | +0.008% | +0.6 |

**Likely cause: truncating the 1/kappa series.** The quadratic q=3 result falls toward the exact value as small kappa is dropped or a cubic
term is added (`scripts/stage2_truncation.py`): kmin=1.5 0.67041, kmin=2 0.67026, kmin=3 0.67019(8) (+2.0), cubic kmin=2 0.67014(10) (+1.0).
The fit error contains no truncation term. These variants were tried AFTER the miss, so they explain it; they do not turn it into a pass.

Locator agreement at fixed kappa (mixed-phase 12^3x24 vs multicanonical): see `scripts/muca_analyze.py stage2m`.
The first multicanonical runs for q=3 and q=4 (kappa=5, 8) had a range that cut off the ordered phase and were discarded and rerun.

## Decision (user, 2026-12-22 ~04:00) and rule for Stage 3, fixed before any Stage 3 data
Stage 2 is accepted despite the q=3 miss. For SU(2)->2T:
- central value: cubic fit in 1/kappa, beta_c = b(1 + c/k + d/k^2 + f/k^3), all scanned kappa on the first-order line, largest volume;
- error: fit error (times sqrt(chi2/dof) if >1) in quadrature with |cubic - quadratic|, plus the L=8 vs L=12 shift;
- plateau: same three-consecutive-e0 rule as Stage 2, uniform e0 = 0.15-0.45;
- the six kappa values are chosen from the map only by where cold and hot branches differ (first-order line), never by beta.
- the result is committed before any pure-2T run or comparison.

### Choice of kappa for Stage 3 (recorded before the second batch; kappa=6 and 8 plateaus had already been seen)
Cold and hot branches differ at kappa=2, 6, 8, 12 (both 8^4 and 12^4). Batch 1: 6, 8, 12. Batch 2: 3, 4, 20. Departures from the strict rule:
- kappa=2 qualifies but is left out: at its jump the two phases are only e=0.145 and 0.24, so at most two grid points can hold a slab.
- kappa=3, 4 show a plaquette jump of >0.2 within one beta step, but no hysteresis at that step; they lie between qualifying kappa.
- kappa=20 is outside the map. It is added because Stage 2 showed the extrapolation error is dominated by the lack of large kappa.
Fits will be reported with and without kappa=3 and kappa=20. The headline stays the pre-set one: cubic, all scanned kappa, 12^3x24.
