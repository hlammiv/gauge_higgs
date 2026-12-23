# Stage 10 result: sharper 2T match (2026-12-22, 11:55 pm). Rules: stage10_rules.md
| | beta_c |
|---|---|
| Higgs, kappa -> infinity (quartic, kappa 8-160, 8^4) | **2.15496(21)** [fit 19, quartic-cubic 8, volume 5; chi2/dof 1.00] |
| pure 2T, same locator, 8^4 | 2.15463(15), difference 1.3 sigma |
| pure 2T, mixed phase, 16^3x32 | 2.15471(10), difference 1.1 sigma |
| earlier Higgs value | 2.1545(28) |

**PASS**; the Higgs error is 13 times smaller. Not blind (pure value known before), rules fixed before the runs. All 22 high points used; dropping small kappa changes nothing (2.1548 to 2.1550).
## Line at kappa = 1.5 to 3 (`scripts/stage10_low.py`; gaps remeasured in 60 short runs, stage10g/)
| kappa | beta_c (8^4) | 8^4 - 6^4 |
|---|---|---|
| 1.5 | 3.944(4) | -.0020 |
| 1.75 | 3.509(8) | -.0078 |
| 2 | 3.223(4) | -.0039 |
| 2.5 | 2.873(4) | -.0042 |
| 3 | 2.678(3) | -.0028 |

Errors include the volume difference. Old: kappa=3 2.677(29); ramps gave kappa = 1.475(50) at beta=4. The original kappa = 1.75 run (8^4) had a phase change at beta* = 3.60; only its integrals are used.
