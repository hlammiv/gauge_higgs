# Stage 13: Sigma(1080) freezing line at kappa = 2 to 4.5 (rules written 2026-12-22, 11:52 pm, before the scan; approved by the user)
Free-energy locator (`ti_betac.py`), 6^4: kappa = 2 2.5 3 3.5 4 4.5; 8^4: 3 4 4.5. 1500 sweeps, kappa integral 4000. beta0 = 9 (kappa >= 3.5), 22 (3, 2.5), 60 (2). 18 to 48 nodes, more where the beta range is long.
Seen before: hot/cold test (stage13/test.txt), both phases stay apart at every kappa. Finite kappa only; the pure value is known, so nothing here is blind.
1. K: one fit per lattice and beta0 of all integrand values (the 8 nodes of each unit, plus the Stage 7 ones for beta0 = 9); terms = first with chi2/dof < 1.5; error = fit (+) one more term.
2. If |beta_c - beta*| > 0.02 beta*, second pass: gap measured between beta* and the estimate, integrated. Where the plaquette gap is small (kappa <= 2.5) the result is also given as kappa_c at fixed beta, using dF/dkappa = 8 W.
3. Error includes |8^4 - 6^4| from the common points. A branch that leaves its phase voids the point.
