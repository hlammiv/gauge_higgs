# Stage 13 result: Sigma(1080) freezing line at kappa = 2 to 4.5 (2026-12-23, 1:50 am)
| kappa | beta_c | lattice | error in kappa terms |
|---|---|---|---|
| 4.5 | 6.344(5) | 8^4 (6^4: 6.349) | |
| 4 | 7.19(2) | 8^4 (6^4: 7.208) | |
| 3.5 | 8.56(2) | 6^4 | .004 |
| 3 | 10.86(5) | 6^4 | .009 |
| 2.5 | 15.9(1) | 6^4 | .007 |
| 2 | 33.8(9) | 6^4 | .011 |

- kappa <= 3: 48 extra kappa-integral nodes and 32 gap runs (second pass, 127 runs). **Change of rule 1 after seeing the data:** one polynomial does not describe the integrand at small kappa' (chi2/dof > 10);
  a spline through the 24 dense nodes is integrated instead, error from every-second-node and statistics. The single-unit fits printed by ti_betac are useless there (beta_c off by up to 30%).
- 6^4 only for kappa <= 3.5; the volume shift at kappa = 4 is -.017. The 8^4 kappa = 3 run is unused (no dense nodes).
- The line ends at kappa_c(beta = infinity) = 1.64(2).
- Three regimes become two where the line crosses beta = 5.7 to 6.0: kappa = 4.8 to 5.05.

**Correction (2026-12-23, night):** the beta integral did not resolve the SU(3) crossover (docs/stage18_su3_diagrams.md): kappa 3: 10.84, 3.5: 8.536, 4: 7.196; 4.5 and above unchanged within .001. kappa 2.5 and 2 are replaced by the 8^4 values 15.79(6) and 33.97(34) of docs/stage20_result.md. (An interim correction of kappa = 2 to 33.0 was wrong: it used hot starts with trapped flux.)
