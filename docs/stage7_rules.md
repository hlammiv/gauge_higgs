# Stage 7: Sigma(1080), locked (6,0) Higgs. Map outcome, new locator, rules (2026-12-22, before the scan)

**Map (84 runs, 4^3x8 and 6^3x12, stage7map/): the mixed-phase locator has no plateau.** b(e0) swings between about 3.8 and 4.5 at kappa = 20-80, with tau up to 900.
Likely reason: the plaquette jumps by about .67 and the interface sticks to lattice layers. The map is not used for any beta_c.

**New locator: free-energy matching** (`scripts/ti_betac.py`, derivation in its header). Each phase is followed from an exactly known point; beta_c is where the bulk free
energies are equal. No pure-H simulation enters: the ordered phase starts from the exact beta = kappa = inf value and comes down in kappa at large beta0.

| Test (desktop, short) | This locator | Known |
|---|---|---|
| pure 2T, L=6 / L=8 | 2.15493(16) / 2.15463(15) | 2.15471(10) |
| 2T, kappa=20, L=6 | 2.2011(9) | 2.20154(1) |
| 2T, kappa=8, L=6 | 2.2833(11) | 2.28484(4) (1.4 sigma) |
| 2I, kappa=20, L=6 | 5.7765(53) | 5.7732(4) |
Two bugs found on the way: W printed with too few digits (gave 2.185 at kappa=20), then a noisy kappa integral, now fitted after subtracting the exact Gaussian part.
First Sigma(1080) value, kappa=20, 4^4: 4.228(4). Test only, not used in the fit.

## Rules
1. kappa = 5, 6, 8, 12, 20, 40, 80; lattices 6^4 and 8^4; beta0 = 9; beta* = 5.5 5.2 4.7 4.4 4.2 4.2 4.2 (inside the two-phase interval of the tiny-lattice test / near the kappa=20 test).
   A run counts only if at beta* the two starts stay in different phases and every point of a branch lies on a smooth curve.
2. K = Gaussian + 2 terms; error includes |2 terms - 1 term| in quadrature.
3. Extrapolation as Stage 6: cubic in 1/kappa, 8^4; drop the smallest kappa while chi2/dof > 3 (at least 5 kept); error = fit (+) |cubic-quadratic| (+) 6^4-to-8^4 shift.
4. Commit the blind value; then ask before pure Sigma(1080), done with the same locator. Match = within 2 sigma.
5. The mixed-phase results for 2T and 2I stand; this method is a third, independent check there.
Estimated cost about 35 core-hours (the mixed-phase scan would have been about 220).

## Amendment, 2026-12-22 6:05 pm, after seeing six 8^4 points (kappa = 5-40), before any extrapolation in kappa
The last step used a constant energy gap between beta* and beta_c. At kappa = 5 (beta* = 5.5, beta_c about 5.77) that is not accurate. For every point: if |beta_c - beta*| > 0.02, the four
runs' worth of gap near beta_c is measured (both phases at beta_c first estimate and halfway) and the equation solved with Simpson's rule for the gap. Applied to all kappa and both lattices alike.
If the two phases do not both survive at the first estimate, the point is dropped and reported.

## Amendment 2, 2026-12-22 6:50 pm, all 14 points seen, before any extrapolation in kappa
Rule 2's two-term fit of the kappa integrand fails for small kappa (chi2/dof 5000, 290, 97 at kappa = 5, 6, 8 on 8^4; about 1 for kappa >= 12). The integrand at beta0 = 9 is ONE function of
u = 1/kappa', measured at 8 points for each of the 7 kappas. So for each lattice: one fit to all 56 values, Gaussian + polynomial in u without constant; number of terms = the smallest with
chi2/dof < 1.5 (at most 14); K(kappa) by exact integration for every kappa. Error: fit (times sqrt(chi2/dof) if > 1) (+) change when one more term is added. The gap correction is redone with the new K.
Rules 3 and 4 are unchanged. The extrapolation with the original rule 2 (error = |2 terms - 1 term|) is reported next to it.

## Second blind prediction, rules fixed 2026-12-22 7 pm before its runs (first one, 4.0375(134), stays on record)
Its error is truncation of the 1/kappa series, so: kappa = 8 10 12 15 20 28 40 60 80 120 160, new runs on 8^4 for all of them (kappa integral 20000 sweeps, beta integral 2000), on 6^4
for the new kappa only (8000 / 3000). 18 nodes per beta integral instead of 14 (checks the integration). beta* = first scan's cubic (Higgs data only).
1. K: amendment 2, using every measured integrand value with 1/kappa' <= 1/8, old and new runs together, per lattice.
2. beta_c per run with this K; old and new runs at the same kappa averaged with the errors of I; the K error is common. Gap correction as amendment 1 where |beta_c - beta*| > 0.02.
3. **Quartic in 1/kappa**, 8^4, kappa >= 8. While chi2/dof > 3 drop the smallest kappa (at least 7 kept).
4. Error = fit (+) |quartic - cubic| on the same points (+) weighted mean over kappa of beta_c(8^4) - beta_c(6^4).
5. Commit, then pure Sigma(1080) (approved by the user together with these runs): same locator, 6^4 and 8^4, 18 nodes. Match = within 2 sigma of the SECOND prediction; the first is compared too.
