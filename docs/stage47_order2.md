# Stage 47: second order in 1/kappa, Sigma(360x3) (started 2026-12-31)
Question: does the complete second order widen the scaling region of the discrete action (first order: docs/stage23_result.md, kappa 2.0-3.7)?

## Action (eps = 1/kappa, v = v1 eps, v1 = dG/(2 C2), <w^a w^a>/dG = v(1 + alpha eps), <Re Tr M>/N = 1 + r1 eps + r2 eps^2, X_p = Re Tr h_p/N)
S = S(first order) - beta (4 r2 + 6 r1^2) eps^2 sum X_p - (beta^2 v^2/2)[alpha/v1 - 4 C_F + N/6] sum F^2 - (beta^2 v^2/4) Tr Mh^2 + (beta^3 v^2/2) F Mh F
Mh: quadratic form of the plaquette sum, S2[w] = (beta/2) w Mh w. (S1^4 enters only at 1/kappa^3; docs/stage27_nlo.md listed it at 1/kappa^2.)
r2 = -C_F v1 alpha/2 + v1^2 (3 C_F^2 - C_F N/2)/24. Sigma(360x3): alpha = 1.90(2), r2 = -.2747(36).
The first-order F^2 term and the beta^3 term are the plaquette action at the links moved along their force, U' = exp(-i v beta F) h (one step of smearing), plus beta^2 v/2 F^2.
- **strict** (HE_ORD=2): series cut at 1/kappa^2. **relaxed** (HE_ORD=3): plaquette action of U' kept whole; tree part >= 0.

## Checks
- Two plaquettes sharing a link, exact coefficient of 1/kappa^2 (`docs/note_inverse_kappa/order2.py`): full weight 2T, 2I, S108, S216 agree within errors (up to 5-20 %); Gaussian weight S1080 1.3998(75) against 1.4098, .4027(82)/.4034, S108 2.381(36)/2.345, S648 .366(12)/.384 (signs as in the output).
- Program `src/heff2.cpp`: F^2, F Mh F, relaxed action and Tr Mh^2 agree with an independent matrix code (`scripts/test_heff2.py`) for S1080 and 2T to 5-6 digits; no drift; heatbath and plain Metropolis agree (.05-.1 % errors).

## Runs: stage47/, p57_desk.jobs (first look, 8^4, hot starts)

## Results (12-31)
b_eq = equivalent plain SU(3) coupling from chi(2,2) / chi(2,3), 8^4 (`scripts/heff_beq.py stage47/a_*.out`; p57, p64, p67):
relaxed: b_eq = beta within about .1 for kappa 2-5 (kappa 2: 5.61/5.64 at 5.6, 6.22/6.27 at 6.2); kappa 1.75: 5.54/5.69 at 5.6, 5.76/6.40 at 6.1; kappa 1-1.5: no scaling.
strict: kappa 4: 5.28/5.28, 5.73/5.73, 6.21/6.18 at beta 5.2, 5.6, 6.0; kappa 3: 6.61/6.50 at 6.1; kappa 2.5: 6.05/6.10 at 5.6; kappa 2: no scaling (5.87/6.93 at 5.6).

Freezing line from free energies (`scripts/heff2_line.py stage47`; 4^4 p59, p60; 6^4 p63):
| kappa | first order | strict | relaxed | Higgs theory |
|---|---|---|---|---|
| 8 | 4.541 | 4.598 | 4.595 | 4.669 |
| 6 | 4.756 | 4.863 | 4.857 | 5.157 |
| 5 | 4.956 | 5.141 | 5.122 | 5.769 |
| 4.5 | 5.109 | 5.372 | 5.342 | 6.344 |
| 4 | 5.334 | 5.822 | 5.697 | 7.196 |
| 3.5 | 5.777 | 7.07 | 6.420 | 8.536 |
| 3.2 | - | none up to 8.5 | 7.116 | - |
| 3 | - | none up to 8 (4^4) | 7.744 | - |
4^4 and 6^4 agree within .06. Check on the first-order line: 4^4 4.541, 4.953, 5.340 (kappa 8, 5, 4); 6^4 5.349 (kappa 4), 5.880 (kappa 3.5; known 5.777): allow .1 at kappa <= 3.5. (HE_LAM does nothing for HE_ORD = 1; the first check runs were invalid and were redone with HE_B1, HE_B2, p62.)

Ordered states (`scripts/heff2_cool.py`, p61: slow cooling and starts from the first-order crystal, 4^4): relaxed form: at every point tried (kappa 2-4, beta 5-10) the best ordered state found has a HIGHER action than the frozen vacuum, by 2-12 per site. (Corrected 1 pm: an earlier version, and a report to the user, gave thresholds beta 5.8-9.2; they came from a wrong formula for the vacuum action.) First order: ordered states win above 2.77 (kappa - .593). Strict: the first-order crystal is metastable down to kappa 2.5, beta 6.5, but its free energy is 3.4-5.4 per site above the disordered phase for kappa 2-3.5, beta 5.5-7 (p65). Not a problem in the scaling region; other crystals than those found are not excluded.

**Scaling region (b_eq >= 5.7 below the freezing line): first order kappa 2.0-3.7; relaxed 2.0 (1.75 fails) to 4.0; strict 2.5 to 4.2; full Higgs theory up to about 5.0.** At fixed kappa the line lies higher (kappa 3.5: 5.78 -> 6.42), i.e. finer lattices. The relaxed form is the better one: b_eq = beta, larger range at small kappa.

## Sigma(36x3) and Sigma(72x3), relaxed form (12-31, p68, p69; alpha = 1.757(12) and 1.826(9))
Formula against the exact two-plaquette calculation with the full weight: 12 of 12 configurations agree within errors (10-20 % or more).
Freezing line, 4^4 (`heff2_line.py stage47 S216`): Sigma(72x3) kappa 6, 5, 4.5, 4, 3.5, 3, 2.75, 2.5: 3.766, 4.006, 4.178, 4.437, 4.808, 5.403, 5.803, 6.28 (slightly extrapolated); first order 4.718 at 3.5; Higgs theory 6.075 (3.5), 7.517 (3).
b_eq (2x2)/(2x3), 8^4: kappa 3: 5.32/5.26, 5.58/5.51, 6.02/5.91 at beta 5.4, 5.7, 6.0; 2.75: 5.51/5.42, 5.72/5.59 at 5.7, 5.9; 2.5: 5.45/5.29, 5.71/5.57 at 5.7, 6.0; 2: no scaling. At the line: about 5.3 (kappa 3), 5.6/5.5 (2.75), 5.9/5.8 (2.5).
So b_eq = 5.7 is reached only for kappa about 2.5-2.65, where the two loops differ by about .14: marginal at best. Cooled ordered states lie above the vacuum everywhere (`scripts/heff2_groups.py`): not the obstacle.
Sigma(36x3): the frozen phase is favoured by 1.6 per site or more at every point tried (kappa 3-6, down to beta 5.6 at kappa 3, 4.0 at kappa 6); b_eq from the metastable hot runs at kappa 3 (5.26/4.50, 5.42/5.23, 5.55/5.05) does not scale. No scaling region.

## Sigma(216x3), relaxed form, and 12^4 check (12-31, p70; alpha = 1.857(18))
Freezing line, 4^4, kappa 6, 5, 4.5, 4, 3.5, 3, 2.5: 4.536, 4.794, 4.995, 5.305, 5.865, 6.90, 8.33 (last two slightly / far extrapolated); Higgs theory 4.767, 5.238 (kappa 6, 5), 6.258 (4), 7.247 (3.5).
b_eq (2x2)/(2x3), 8^4, beta 5.7, 6.0: kappa 4: 5.80/5.80, 6.29/6.22; 3.5: 5.70/5.69, 6.13/6.05; 3: 5.67/5.65, 6.06/5.92; 2.5: 5.61/5.58, 5.99/5.85; 2: 5.45/5.52, 5.73/5.78. (kappa 4 points and 3.5 at 6.0 lie above the freezing line: metastable.)
Scaling region: kappa about 2.0-3.65 (first order 2.8-3.5; Higgs theory up to about 4.5). Cooled ordered states: 3-8 per site above the disordered phase where both were computed nearby.
12^4, Sigma(360x3), relaxed: b_eq at beta 5.7: kappa 2 5.73/5.76, 3 5.73/5.71, 3.5 5.73/5.71; beta 6.1: 6.15/6.17, 6.22/6.13, 6.18/6.13; kappa 4, beta 5.6: 5.63/5.63. No drift. The 8^4 results hold: kappa 2.0-4.0.
