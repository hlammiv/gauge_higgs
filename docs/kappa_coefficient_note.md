# The 1/kappa coefficient of beta_c: a missing term (2026-12-22, written before any kappa=3, 4, 20 result was read)

beta_c = beta_H (1 + c/kappa + ...). The plan used c1 = C_F dimG / C_2(sigma) (reduction of <Re Tr U_p> by link fluctuations:
1/q^2 for U(1), 0.1875 for 2T). At the same order there is a second-cumulant term. With U = h exp(i theta.T), the plaquette also has a term
LINEAR in theta, proportional to the imaginary (vector) part s_p of the background plaquette h_p, which gives per link
    delta F = -(1/2) beta^2 v < |sum_{p at link} s_p|^2 >,   v = theta variance = 1/(2 kappa q^2) [U(1)],  1/(8 kappa) [2T, with s/2].
It is larger in the disordered phase, so it RAISES beta_c. It vanishes for q=2 (background plaquettes +-1).
Hand estimate: six independent plaquettes per link, s=0 in the ordered phase, rough plaquette values (so ~20-30%):

| case | c1 | second term | sum | measured c |
|---|---|---|---|---|
| q=2 | 0.250 | 0 | 0.250 | 0.243-0.254 |
| q=3 | 0.111 | ~0.043 | ~0.15 | 0.138-0.147 |
| q=4 | 0.0625 | ~0.047 | ~0.11 | 0.097-0.104 |
| 2T  | 0.1875 | ~0.19 | ~0.38 | 0.37 from the exact quadratic through kappa=6, 8, 12 (seen before this estimate) |

Status: an estimate, not a derivation with controlled error. c stays free in every fit; this note changes no fit rule.
