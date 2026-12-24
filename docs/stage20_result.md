# Stage 20: SU(3) freezing lines close to the beta = infinity end, 8^4 (2026-12-23)
Free energies as in stage 18 with beta0 = 100, 36 kappa nodes per group (`scripts/stage20_analyze.py`, output stage20/analysis.txt). The two phases differ little in energy here, so beta_c has a visible error; expressed as an error in kappa it is below .008 everywhere.

| group | kappa | beta_c | same as error in kappa |
|---|---|---|---|
| 36x3 | 1.6 | 54.1(3.5) | .008 |
| 36x3 | 1.75 | 23.07(52) | .007 |
| 36x3 | 2 | 12.76(13) | .007 |
| 72x3 | 1.8 | 44.2(1.0) | .004 |
| 72x3 | 2 | 21.83(22) | .004 |
| 216x3 | 1.8 | 43.9(7) | .004 |
| 216x3 | 2 | 24.17(18) | .003 |
| 360x3 | 1.8 | 73.0(1.9) | .005 |
| 360x3 | 2 | 33.97(34) | .004 |
| 360x3 | 2.5 | 15.79(6) | .004 |

**Check 1:** 36x3 at kappa = 2 with beta0 = 22 (stage 19) gives 12.64(8), here 12.76(13): .8 sigma. The figure uses the weighted mean 12.67.
**Check 2:** 1/beta_c, quadratic in kappa through the points with kappa <= 2.5, reaches zero at kappa_c = 1.495(9), 1.621(11), 1.577(12), 1.638(10). The spin model gave 1.48(2), 1.625(25), 1.58(2), 1.64(2). Fit errors are statistical; the choice of a quadratic is not included.
**Problem found:** hot starts (random H links) get trapped flux above beta ~ 18: action too high by 1-5 %, scattered. All disordered-phase nodes above beta = 8 were redone from a random gauge transform of U = 1 (OM_START=gauge, stage20r/), and the plain SU(3) curve too (su3curve/g_*). Below beta ~ 13 old and new starts agree; earlier results with beta_c < 13 change by less than .05.
**Size check (stage 21, 6^4, all ten points; errors in brackets are absolute):**
| group | kappa | 6^4 | 8^4 | difference / sigma |
|---|---|---|---|---|
| 36x3 | 1.6 | 55.41(2.43) | 54.09(3.46) | +0.3 |
| 36x3 | 1.75 | 22.65(0.44) | 23.07(0.52) | -0.6 |
| 36x3 | 2 | 12.96(0.09) | 12.76(0.13) | +1.3 |
| 72x3 | 1.8 | 43.94(0.86) | 44.23(1.05) | -0.2 |
| 72x3 | 2 | 21.92(0.18) | 21.82(0.22) | +0.3 |
| 216x3 | 1.8 | 44.09(0.78) | 43.92(0.75) | +0.2 |
| 216x3 | 2 | 24.48(0.23) | 24.16(0.18) | +1.1 |
| 360x3 | 1.8 | 73.39(1.02) | 73.04(1.94) | +0.2 |
| 360x3 | 2.5 | 15.78(0.05) | 15.79(0.06) | -0.1 |
| 360x3 | 2 | 34.04(0.27) | 33.97(0.34) | +0.2 |

chi2 3.5 for 10 points, largest 1.3 sigma: no finite-size shift seen, within errors of .3 to 9 %. The beta = 0 nodes of the kappa integral are the same runs on both sides, so the errors are slightly correlated.

**Form of the fit for the beta = infinity end** (`scripts/stage20_ends.py`; 1/beta_c against kappa, 8^4):
| group | quadratic, kappa <= 2.5 | other acceptable curved fits | straight line, kappa <= 2 | spin model |
|---|---|---|---|---|
| 36x3 | 1.497(8) | 1.505 | 1.467 | 1.48(2) |
| 72x3 | 1.621(11) | 1.613-1.623 | 1.605 | 1.625(25) |
| 216x3 | 1.577(12) | 1.563-1.582 | 1.555 | 1.58(2) |
| 360x3 | 1.638(11) | 1.626-1.640 | 1.626 | 1.64(2) |

Two fits for 36x3 are rejected (chi2 42 and 19 for 2 degrees of freedom). The curved fits move the end by at most .014; the straight line, which ignores visible curvature, by up to .03.
