# Stage 10: sharper 2T match and the 2T line at kappa = 1.5-3 (rules written 2026-12-22, 10:20 pm, before the runs)
NOT blind: pure 2T is known (2.15471(10), 16^3x32). The rules are fixed first so that they cannot be tuned.
**Runs.** Locked model, free-energy locator `ti_betac.py`, 18 nodes per beta integral, 4000 sweeps, kappa integral 10000, beta0 = 6 for all, 6^4 and 8^4.
High: kappa = 8 10 12 15 20 28 40 60 80 120 160 (beta* from the mixed-phase curve). Low: kappa = 1.5 1.75 2 2.5 3 (beta* = 4.0 3.6 3.25 2.92 2.7; hot and cold starts stay apart there in an 8^4 test).
**Analysis**, as for the second Sigma(1080) prediction:
1. K from one fit per lattice of all integrand values with 1/kappa' <= 1/8 (high) or all of them (low), number of terms = first with chi2/dof < 1.5; error = fit (+) one more term.
2. beta_c(kappa) = beta* + (3 ln 24 + K - I)/DeltaE. If |beta_c - beta*| > 0.02 the gap is measured between them, or the point is rerun at the new beta*.
3. High: quartic in 1/kappa on 8^4; while chi2/dof > 3 drop the smallest kappa (at least 7 kept). Error = fit (+) |quartic - cubic| (+) mean 8^4 - 6^4 shift.
4. Match = within 2 sigma of pure 2T from the SAME locator and lattice (8^4: 2.15463(15)); 16^3x32 is compared too.
5. Low: quote 8^4, error includes |8^4 - 6^4|. A branch that leaves its phase (jump in a_dis or a_ord) voids the point.
