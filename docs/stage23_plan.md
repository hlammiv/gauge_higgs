# Stage 23: phase diagram of the leading-order discrete action, Sigma(360x3) (plan written 2026-12-23, 10:50 pm, before the runs; approved: 18 cores lenore, desktop and loranne filled)
Action and code: docs/effective_H_action.md, src/heff.cpp. Not blind: 4^4 looks (stage22/) were used to set the ranges.
Seen on 4^4: frozen phase ends near kappa ~ 3.2 (at kappa = 3 the disordered free energy stays below 3 ln|H| for beta <= 8.2); at large beta and small kappa a third state (a ~ 3, x ~ 4.5-6, negative action) takes over, an artifact of truncating at 1/kappa.
1. **Freezing line:** `heff_betac.py`, kappa = 40 20 12 8 6 5 4.5 4 3.75 3.5 3.35 3.25 on 6^4 (2000 sweeps) and 8^4 (1000). Quote 8^4, error includes |8^4 - 6^4|. If |beta_c - b*| times the change of the jump matters (|beta_c - b*| > .05), rerun at the new b*.
   A point is void if a branch leaves its phase (jump in the printed a_dis or a_ord).
2. **Scaling:** Wilson loops of h, 12^4, two seeds, kappa = 2.5 3 3.25 3.5 4 5 at several beta below the line. b_eq from chi(2,2), checked with chi(2,3) and chi(3,3) against plain SU(3) 12^4 (stage 9). Onset = b_eq 5.7 and 6.0 as before.
   If the three disagree by more than .05 and 2 sigma: "no single equivalent coupling".
3. **Third state:** hot and cold starts on 4^4 over kappa = .7-6, beta = 2-40; boundary only by comparing energies and which state survives, so approximate.
