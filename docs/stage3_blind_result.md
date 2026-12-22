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

## Update rule (written before any kappa=40, 80 run)
Add kappa=40 and 80, same e0 grid and lattices. Same recipe: cubic in 1/kappa, ALL kappa (3-80), 12^3x24; error = fit (+) |cubic-quadratic| (+) L shift.
The first blind number stays on record. Only after the updated number is committed does pure 2T run, with the same locator, e0 grid (0.15-0.45),
lattices, sweeps and plateau rule. Comparison: difference / combined error; "match" means within 2 sigma, whatever the literature value.

## UPDATED BLIND result (kappa = 40, 80 added; still before any pure-2T run)

    beta_c(kappa -> infinity) = 2.1545 +- 0.0028

12^3x24: kappa=40 2.17743(8), kappa=80 2.16583(42). Cubic, all eight kappa: 2.15450, fit 0.00034 (chi2/dof 2.0, dof 4) (+) |cubic-quadratic| 0.0028
(+) L shift 0.0001. Slope c = 0.42. Consistent with the first blind number, 2.1525(84).

## UNBLINDED (2026-12-22, after commit 877b616)

| | beta_c |
|---|---|
| SU(2)+spin-3 Higgs, kappa -> infinity (blind) | 2.1545(28) |
| pure 2T, same locator, 12^3x24 | 2.15458(20) |
| pure 2T, same locator, 8^3x16 | 2.15459(42) |

**Match by the pre-set criterion (< 2 sigma): difference 0.0001, far inside the 0.0028 error.** Pure-2T mode was checked against an independent
numpy code (`scripts/check_pure2T.py`) at beta = 1.0, 1.8, 2.8. Figure: `stage3_matching.png`.
Published hysteresis/small-lattice values, 2.24(8) and 2.25(5), lie above ours by 1.1 and 1.9 of their sigma.
Limits: phi is locked to one orbit by construction (a real potential is Stage 4); only beta_c is compared so far, not Wilson loops; one locator
for SU(2) (the second was checked only on U(1)); volumes up to 12^3x24.
