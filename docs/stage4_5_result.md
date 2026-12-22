# Stage 4, Stage 5, second locator and 16^3x32: results (2026-12-22)

Rules: `docs/stage4_5_rules.md` (committed before the runs). Tables: `stage45*/summary*.txt`. No failed jobs.

## Pure 2T beta_c
| locator | lattice | beta_c |
|---|---|---|
| mixed phase | 8^3x16 | 2.15459(42) |
| mixed phase | 12^3x24 | 2.15458(20) |
| mixed phase | 16^3x32 | 2.15471(10) |
| multicanonical, weight 244 | 4^4 / 5^4 / 6^4 | 2.15656(13) / 2.15500(8) / 2.15477(7) |

Published: 2.24(8), 2.25(5) (hysteresis, small lattices). 16^3x32 was an extra volume, not covered by a rule written beforehand; it uses the Stage 3 plateau rule.
Second locator against the mixed-phase value at finite kappa (6^4: two seeds each, more than 80 crossings per seed; seed errors from two seeds are rough):
| kappa | 4^4 | 5^4 | 6^4 | mixed phase 12^3x24 |
|---|---|---|---|---|
| 8 | 2.29053(12) | 2.28603(9) | 2.28484(4) | 2.2844(3) |
| 20 | 2.20510(9) | 2.20213(8) | 2.20154(1) | 2.2013(1) |
| inf | 2.15656(13) | 2.15500(8) | 2.15477(7) | 2.15458(20) |

Rule (L-to-L shift as systematic error: .0012, .0006, .0002): agreement at all three. PASS.

## Potential instead of locking (12^3x24): PASS
Delta = beta_c(kappa, r) - beta_c(locked).
| kappa | r=3 | r=10 | r=30 | r -> inf |
|---|---|---|---|---|
| 8 | +.00776(30) | +.00437(45) | +.00190(32) | +.00041(67) |
| 20 | +.00044(24) | +.00053(19) | +.00042(14) | +.00034(27) |
| 40 | -.00055(15) | -.00007(19) | -.00024(18) | -.00037(34) |

kappa -> inf at fixed r: -.00082(91), -.00034(67), -.00098(52) for r = 3, 10, 30 (largest: 1.9 sigma). All tests within 2 sigma.
Unexplained: the single point kappa=40, r=3 is 3.7 sigma low (3e-4 relative). Orbit check: 9 of 9 runs started on the U(1) orbit end in 2T (same V2).
A single-phase L=4 run at kappa=8, r=3 did stay on the U(1) orbit, so metastability is possible at r=3.

## Wilson loops at matched coupling, 8^4: PASS
23 of 24 within 2 sigma; the miss is W(2,2) at beta_H=2.0, 2.6 sigma. All 12 confined-side loops are high (0.0 to 2.6 sigma); they share the errors of beta_c(kappa),
so they are correlated. Corrections at finite kappa fall roughly as 1/kappa: W(2,2) at beta_H=2.0 is off by 41% at kappa=8, 3.2% at kappa=80.
