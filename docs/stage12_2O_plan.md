# Stage 12 plan: SU(2) + spin-4 Higgs -> 2O, blind (draft 2026-12-22, nothing run)
Higgs irrep j = 4, |H| = 48. Codes already take 2O (orbit_mixed, orbit_scan, ti_betac, su2_loops_g). **No pure-2O run and no published number may set a window.** Leading 1/kappa shift: relative coefficient
C_F dim G/C_2 = (3/4)(3)/20 = 0.113.
1. Checks: W(hU) = W(U) and beta = 0 one-link integral for 2O. Coarse hot/cold map, kappa = 3-80, beta = 1-9, L = 6: gives beta* and the two-phase intervals. About 3 core-hours.
2. Free-energy scan as Stage 10: kappa = 8 10 12 15 20 28 40 60 80 120 160, 6^4 and 8^4. About 20 core-hours. Same fit rules; beta0 from the map, with the pure-H correction below 1e-5 (needs beta0 >= 8.6).
3. Commit the blind value, then pure 2O with the same locator, 6^4 and 8^4. About 3 core-hours. Match = within 2 sigma.
4. Cross-check by the mixed-phase locator at kappa = 8, 20, 40, 8^3x16: about 10 core-hours.
5. Phase diagram (low kappa, beta = infinity end) and loops below the line for the regime question: about 15 core-hours.
Total about 50 core-hours. Costs are scaled from 2T timings (2O has twice the elements), not measured.

## Rules fixed from the map (2026-12-22, about 10:27 pm, before the scan; finite-kappa Higgs runs only)
Approved by the user. Map: stage12/map/. W and one-link checks pass (17/17). First order for kappa >= 3. On 8^4, 600 sweeps, hot and cold differ for beta = 3.35-3.40+ (kappa 8), 3.20-3.35 (20), 3.15-3.30 (80).
- beta* = 3.185 + 1.45/kappa (inside every interval; any value inside would do). beta0 = 8.8. 18 nodes, 4000 sweeps, kappa integral 10000, 6^4 and 8^4, kappa = 8 10 12 15 20 28 40 60 80 120 160.
- K: one fit per lattice over all integrand values with 1/kappa' <= 1/8; terms = first with chi2/dof < 1.5; error = fit (+) one more term.
- If |beta_c - beta*| > 0.02: measure the gap at beta*, half way and at the estimate, and integrate it (amendment 1 of stage 7).
- Quartic in 1/kappa on 8^4; while chi2/dof > 3 drop the smallest kappa (at least 7 kept). Error = fit (+) |quartic - cubic| (+) mean 8^4 - 6^4 shift.
- Commit, then pure 2O (ti_pure.py 2O, 6^4 and 8^4, beta* = the prediction, beta0 = 8.8). Match = within 2 sigma. **No pure 2O before that commit.**
