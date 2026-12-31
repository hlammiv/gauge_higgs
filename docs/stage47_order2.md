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
