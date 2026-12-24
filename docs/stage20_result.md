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
Size check: 8^4 only here. At kappa >= 2.5 the 6^4 and 8^4 lines agree (stage 18).
