# Stage 3 BLIND result: orbit-locked SU(2) + spin-3 Higgs, kappa -> infinity (2026-12-22)

No pure-2T run exists in this program at the time of this commit. Rule: `docs/stage2_result.md` (fixed before any SU(2)->2T scan).

    beta_c(kappa -> infinity) = 2.1525 +- 0.0084

Central value: cubic in 1/kappa, kappa = 3, 4, 6, 8, 12, 20, 12^3x24 (chi2/dof 1.5, dof 2).
Error: fit 0.0012 (+) cubic-minus-quadratic 0.0081 (+) L=8-to-L=12 shift 0.0022, in quadrature.

| kappa | beta_c 12^3x24 | beta_c 8^3x16 |
|---|---|---|
| 3 | 2.677(29) | 2.639(31) |
| 4 | 2.4806(4) | 2.481(33) |
| 6 | 2.3390(3) | 2.3381(18) |
| 8 | 2.2844(3) | 2.2829(15) |
| 12 | 2.2359(2) | 2.2361(11) |
| 20 | 2.2013(1) | 2.2013(9) |

Variants (12^3x24): cubic without kappa=3: 2.1525(16); cubic without kappa=20: 2.1439(52); quadratic, all: 2.1606(18), chi2/dof 29, rejected.
Weak points: kappa=3 has only two usable e0 points, so its rule-made error is large and it carries almost no weight; the cubic therefore
rests on five points. The extrapolation error dominates and only larger kappa will reduce it. One run (L12 k3 e0=0.15) has tau ~ 790 and is unreliable.
