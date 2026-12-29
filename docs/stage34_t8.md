# Stage 34: T_c / sqrt(sigma) at time extent 8 (12-28, complete)
Reference (hep-lat/0307017, table read from the source): SU(2) T = 8 beta_c 2.5090(6), .7008(34); SU(3) 6.0625(18), .6421(31); continuum .7091(36), .6462(30).
Who can reach it: 2T, 2O, 2I inside their windows (2T near the top, s about 1.28 of 1.32). Sigma(36x3), Sigma(72x3): windows end at b 5.90, 5.86: no.
Windows extended (12^4, b from 2x2 / 2x3; crystals of the 4^4 and 3^3 kind, two runs each, all melt; `p34_a_desk.jobs`):
Sigma(216x3): s = 1.4 6.024(5)/6.031(8), 1.45 6.018(7)/6.009(10): b SATURATES at about 6.02, below the 6.06 needed. Finest test for this group: T = 6.
Sigma(360x3): s = 1.10 6.098(2)/6.074(3), 1.12 6.155(1)/6.130(2), 1.14 6.198(1)/6.171(3): window 1-1.14; exponent per site 19.1 s (6^4, s = 1.12) against 13.4 s frozen, so the advantage of the unfrozen state (14.3 at s = 1) grows with s. The two ratios differ by .025.
Runs: SU(2) groups `p34_a_lenore/loranne.jobs` (24^3 x 8, 20^4), Sigma(360x3) `p34_b_desk.jobs` (24^3 x 8, 18^4 at s = 1.087).
2O, T = 8 (final): peak s_c = 2.4970(27) (b 2.514(3), published 2.5090(6)), sqrt(sigma) at s = 2.5 .1770(21) (t = 2), .1768(13) (t = 1), 20^4. T_c/sqrt(sigma) = .699(10) (t = 2), .699(9) (t = 1) against .7008(34): -.3 +- 1.6 %. (T = 4 +5.0 +- 3 %, T = 6 -.7 +- 2 %.)
2I, T = 8 (final): s_c = 2.523(6) (b 2.520(6)), sqrt(sigma) at s = 2.51 .1807(23); T_c/sqrt(sigma) = .723(18) (t = 2), .721(16) (t = 1): +3.2 +- 2.7 %.
Sigma(360x3), T = 8 (final): too slow for a susceptibility peak, so s_c is bracketed by deconfined starts (24^3 x 8, 6000 sweeps, two seed configurations). End state: s = 1.075 2/2 confined, 1.083 2/2 confined, 1.09 3/4 deconfined, 1.098, 1.106, 1.115, 1.125 2/2 deconfined each. s_c = 1.090(6); the error is a reading of the bracket, not a fit. Hot starts are consistent but slow: at 1.098-1.125 several had not deconfined by the end, so they only give a weak upper bound. sqrt(sigma) (18^4): s = 1.087 .2001(27) (t = 2), .2020(15) (t = 1); s = 1.105 .1922(42), .1896(25). T_c/sqrt(sigma) = .629(12) (t = 2), .626(14) (t = 1) against .6421(31): -2.0 +- 2.0 %, -2.6 +- 2.3 %.
2T, T = 8 (final): 24^3 x 8 at eleven couplings 1.19-1.31, peak s_c = 1.246(23) (b 2.500/2.496, -.4 %). sqrt(sigma) (t = 2): .1873(25) at s = 1.22 (18^4, 16 runs; the ratio below used 15 of them, .1868(26)), .1733(33) at 1.28 (20^4); t = 1 .1869(14), .1730(19). T_c/sqrt(sigma) = .692(22) (t = 2), .693(21) (t = 1): -1.3 +- 3.2 %. The error is mostly s_c. An earlier -6 +- 4 % came from a peak at the edge of the data (1.223).

## Result
| group | s_c | T_c/sqrt(sigma) (t = 2) | difference from SU(N) at T = 8 |
|---|---|---|---|
| 2T | 1.246(23) | .692(22) | -1.3 +- 3.2 % |
| 2O | 2.4970(27) | .699(10) | -.3 +- 1.6 % |
| 2I | 2.523(6) | .723(18) | +3.2 +- 2.7 % |
| Sigma(360x3) | 1.090(6) | .629(12) | -2.0 +- 2.0 % |

chi2 = 2.6 for 4 groups. Sigma(36x3), Sigma(72x3), Sigma(216x3) cannot reach T = 8 with the present tunings (windows end at b 5.90, 5.86, 6.02; 6.06 needed).

CORRECTION (12-29) for Sigma(360x3): the 18^4 tension runs had only 700 sweeps before measuring and still drift. Without the first 6 of 20 blocks: sqrt(sigma) s = 1.087 .1969(31) (t = 2), .1996(17) (t = 1); s = 1.105 .1868(47), .1861(28). T_c/sqrt(sigma) = .641(15) (t = 2), .634(16) (t = 1): -.2 +- 2.5 %, -1.3 +- 2.5 % (was -2.0 +- 2.0 %). 2T, 2O, 2I: no change beyond errors.
