# Stage 12 plan: SU(2) + spin-4 Higgs -> 2O, blind (draft 2026-12-22, nothing run)
Higgs irrep j = 4, |H| = 48. Codes already take 2O (orbit_mixed, orbit_scan, ti_betac, su2_loops_g). **No pure-2O run and no published number may set a window.** Leading 1/kappa shift: relative coefficient
C_F dim G/C_2 = (3/4)(3)/20 = 0.113.
1. Checks: W(hU) = W(U) and beta = 0 one-link integral for 2O. Coarse hot/cold map, kappa = 3-80, beta = 1-9, L = 6: gives beta* and the two-phase intervals. About 3 core-hours.
2. Free-energy scan as Stage 10: kappa = 8 10 12 15 20 28 40 60 80 120 160, 6^4 and 8^4. About 20 core-hours. Same fit rules; beta0 from the map, with the pure-H correction below 1e-5 (needs beta0 >= 8.6).
3. Commit the blind value, then pure 2O with the same locator, 6^4 and 8^4. About 3 core-hours. Match = within 2 sigma.
4. Cross-check by the mixed-phase locator at kappa = 8, 20, 40, 8^3x16: about 10 core-hours.
5. Phase diagram (low kappa, beta = infinity end) and loops below the line for the regime question: about 15 core-hours.
Total about 50 core-hours. Costs are scaled from 2T timings (2O has twice the elements), not measured.
