# Stage 7 BLIND result: SU(3) + (6,0) Higgs, kappa -> infinity (2026-12-22)

**beta_c(kappa -> infinity) = 4.0375 +- 0.0134** (`stage7_rules.md` with amendments 1 and 2, `scripts/stage7_analyze.py`; 14/14 scan points, none failed or dropped before the fit rule).
- Cubic in 1/kappa on 8^4, kappa = 8 to 80. kappa = 5 and 6 are removed by the rule (chi2/dof 27, 29; then 1.6). Five points, four parameters.
- Error: fit 0.0020 (+) |cubic-quadratic| 0.0132 (+) 6^4-to-8^4 shift 0.0007.
- With the original rule 2 instead of amendment 2: 4.0395(121). Its variants kappa>=6 4.0441(67), kappa>=8 4.0462(76).
- **Both amendments were made after seeing scan points** (six for the first, all for the second), because of measured failures (gap not constant; integrand fit chi2/dof up to 5000).
  Neither was made after seeing an extrapolated value.
- The errors of K at different kappa are correlated (one common fit); the extrapolation treats them as independent. They are small next to the quoted error.
- Published pure Sigma(1080): 3.935(5), known beforehand and used for no choice. This result is 7 combined sigma HIGHER (for 2T and 2I ours was lower).
- Pure Sigma(1080) has NOT been run in any form when this is committed. Match = within 2 combined sigma, same locator.

```
L=6 integrand fit chi2/dof by number of terms: {1: 1719.14, 2: 826.87, 3: 357.35, 4: 19.71, 5: 18.58, 6: 3.82, 7: 1.72, 8: 1.2, 9: 0.94, 10: 0.95, 11: 0.97, 12: 1.0, 13: 1.02, 14: 1.12, 15: 1.07} used 8
  L=6 kappa=5   K=8.36884(0.00377) beta_c=5.77451(0.00215)   original rule 2: 5.81340(0.09148)
  L=6 kappa=6   K=6.51039(0.00368) beta_c=5.15887(0.00135)   original rule 2: 5.13576(0.13892)
  L=6 kappa=8   K=4.39009(0.00407) beta_c=4.66996(0.00122)   original rule 2: 4.65688(0.05248)
  L=6 kappa=12  K=2.75842(0.00369) beta_c=4.38897(0.00101)   original rule 2: 4.38694(0.00546)
  L=6 kappa=20  K=1.62174(0.00333) beta_c=4.23076(0.00085)   original rule 2: 4.22943(0.00101)
  L=6 kappa=40  K=0.80702(0.00399) beta_c=4.13133(0.00098)   original rule 2: 4.13082(0.00067)
  L=6 kappa=80  K=0.40365(0.00318) beta_c=4.08531(0.00077)   original rule 2: 4.08483(0.00079)
L=8 integrand fit chi2/dof by number of terms: {1: 2265.92, 2: 1159.91, 3: 507.07, 4: 27.21, 5: 25.82, 6: 3.99, 7: 1.22, 8: 0.99, 9: 0.85, 10: 0.84, 11: 0.84, 12: 0.86, 13: 0.88, 14: 0.89, 15: 0.99} used 7
  L=8 kappa=5   K=8.35941(0.00586) beta_c=5.76857(0.00330)   original rule 2: 5.79842(0.09561)
  L=8 kappa=6   K=6.50582(0.00398) beta_c=5.15729(0.00145)   original rule 2: 5.13911(0.13999)
  L=8 kappa=8   K=4.38599(0.00350) beta_c=4.66883(0.00105)   original rule 2: 4.65643(0.05270)
  L=8 kappa=12  K=2.75521(0.00386) beta_c=4.38803(0.00105)   original rule 2: 4.38818(0.00425)
  L=8 kappa=20  K=1.61869(0.00305) beta_c=4.22991(0.00078)   original rule 2: 4.23035(0.00107)
  L=8 kappa=40  K=0.80102(0.00369) beta_c=4.12988(0.00091)   original rule 2: 4.12962(0.00072)
  L=8 kappa=80  K=0.39973(0.00230) beta_c=4.08433(0.00056)   original rule 2: 4.08592(0.00106)
AMENDED kappa>=5: 4.02697 +- 0.05571 [fit 0.00533, order 0.05543, L 0.00171] c=1.180 chi2/dof cubic 26.63 quadratic 1414.47 
AMENDED kappa>=6: 4.02914 +- 0.04202 [fit 0.00607, order 0.04158, L 0.00013] c=1.133 chi2/dof cubic 28.83 quadratic 820.72 
AMENDED kappa>=8: 4.03747 +- 0.01335 [fit 0.00203, order 0.01318, L 0.00067] c=0.935 chi2/dof cubic 1.64 quadratic 49.39 <== RESULT BY THE RULE
ORIGINAL RULE 2 kappa>=5: 4.03950 +- 0.01212 [fit 0.00464, order 0.01086, L 0.00274] c=0.907 chi2/dof cubic 2.62 quadratic 9.06 <== RESULT BY THE RULE
ORIGINAL RULE 2 kappa>=6: 4.04413 +- 0.00674 [fit 0.00368, order 0.00222, L 0.00518] c=0.792 chi2/dof cubic 1.13 quadratic 0.97 
ORIGINAL RULE 2 kappa>=8: 4.04618 +- 0.00759 [fit 0.00379, order 0.00033, L 0.00657] c=0.740 chi2/dof cubic 0.45 quadratic 0.23 
```
