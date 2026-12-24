# Stage 16: rest of the 2O campaign (2026-12-23)
**Cross-check by the mixed-phase locator, 8^3x16 (21 runs).** Plateau rule of stage 3:
| kappa | mixed phase | free energy 8^4 | difference |
|---|---|---|---|
| 8 | 3.3756(88); the two central points give 3.3751 | 3.3759(7) | -.0003 to -.0008 |
| 20 | 3.2542(4) | 3.2552(5) | -.0010 |
| 40 | 3.2187(6) | 3.2198(4) | -.0011 |

The two methods agree within .0011. That is 1.5-1.6 sigma of the quoted errors, and smaller than the 6^4 -> 8^4 drift of the free-energy values (-.0026). Weak points: the plateau fits have chi2/dof 4.5-9, and the slab contrast is below the .15 mark in every run
(8^3x16 is small); at kappa = 8 the rule picks a window at the edge of the plateau, hence its large error.
**Line at small kappa** (8^4, spline K): kappa 1.25: 6.86(2), 1.5: 5.80(1), 2: 4.720(7), 2.5: 4.217(6), 3: 3.935(5), 4: 3.659(4), 5: 3.529(4), 6: 3.455(3). kappa = 2 was rerun at beta* = 4.75 because a branch left its phase at 4.85 (old files in stage16/old).
**beta = infinity end:** kappa_c = .5125(25), first order (12^4: hot and cold apart at .515-.525, slab orders from .515).
**Regimes:** b = beta within .012 for beta 2.2-2.4 at kappa = 3, 6, 12, 40, infinity (12^4 loops, one seed); the line is at beta >= 3.18. Scaling starts at 2.2-2.3, so three regimes at every kappa from 3 to infinity, as for 2I.
**kappa ramps between the last free-energy point and the beta = infinity end** (8^4, step .025, hot and cold starts; the value is the middle of the interval in which the two starts disagree, the error its half-width):
beta 8: 1.113(25), 10: .963(25), 14: .800(38), 24: .675(38). They continue the free-energy points (kappa = 1.25 at beta = 6.86) smoothly to kappa_c = .5125.

Note: the two kappa = 2.5 files were moved to stage16/old by mistake with the kappa = 2 rerun; copied back, the line script now gives 4.2164(43) (6^4: 4.2238(30)).
