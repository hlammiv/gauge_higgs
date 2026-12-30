# Stage 35: glueball masses 0++ and 2++ for all seven groups (12-28, prepared, runs not started)
Why: a second observable besides T_c/sqrt(sigma). Reference: hep-lat/0404008, tables for SU(2), SU(3) with a sqrt(sigma), a m(0++), a m(2++) at the couplings of T = 4, 5, 6, 8 (read from the source); continuum m/sqrt(sigma): SU(2) 3.78(7), 5.45(11); SU(3) 3.55(7), 4.78(9). Compare at EQUAL a sqrt(sigma), not with the continuum: 0++ of the Wilson action is strongly lowered on coarse SU(3) lattices (2.4 at beta 5.69). Such lattice effects depend on the action, so a deviation of 0++ on coarse lattices alone is not a sign of different physics; it must shrink on finer ones. 2++ is less sensitive.
Code: `loopact` OC_GLB=1 together with OC_TOR (same smeared links), `scripts/glueball.py` (9 operators, combination from C(0)^-1 C(1), 0++ with average subtracted; main result distance 2).
Tests: string tension output unchanged; gauge transformed lattice gives the same numbers to 3e-9; unsmeared averages .633, .428, .228 (one lattice) against loops .636, .432, .229; no NaN for Sigma(36x3), Sigma(360x3).
Short run 2O, 12^4, s = 2.4 (10 x 1200 sweeps, distance 2): sqrt(sigma) .256(6), 0++ 1.09(6), 2++ 1.35(7); SU(2) at beta 2.40 (hep-lat/0103027): .2634(14), .953(19), 1.50(5).
Runs prepared: `p35_a_*.jobs`, each group at 12^4 and 14^4, 10 x 5000 sweeps.

## Results (12-29): 140 runs done
Slow start: for Sigma(36x3) s = 1.02 and Sigma(216x3) s = 1.17 (14^4) the loop averages still rise over the first 1000-2000 sweeps after a hot start; this drift looks like a very light 0++ (.98, 1.65 in units of sqrt(sigma)). `GB_SKIP=6` drops the first 6 of 20 blocks of each run; used for all points. Tables `stage35/table_skip{0,6,10}.txt` (`scripts/glueball_table.py`), references at equal a sqrt(sigma).
In that table d1 = mass from C(1)/C(2), d2 = from C(2)/C(3). Mean deviation from SU(2) / SU(3):
| | 0++ d1 | 0++ d2 | 2++ d1 | 2++ d2 |
|---|---|---|---|---|
| 2T, 2O, 2I | +5.1(1.6) % | +.7(3.5) % | +3.7(1.5) % | +9.6(6.3) % |
| four SU(3) groups | +7.5(2.5) % | -3.8(5.1) % | -2.4(2.2) % | -29(5) %, see below |
d1 can only be too high (excited states), and 0++ falls to the reference at d2. OPEN: 2++ d2 of the SU(3) groups is low. The weighted mean exaggerates (low masses get small errors), but in terms of C(3)/C(2) against the reference it is still about 3.6 combined errors (SU(2) groups: 1.9 the other way). Signal there is about 2 % of C(0). Not explained: needs more statistics.

Check of the older tension runs for the same drift (first 6 of 20 blocks dropped): T = 4-6 points unchanged within errors (slow groups had 4000 sweeps before measuring). Sigma(360x3) at T = 8 had only 700: see stage34.
Raw files stage35/G_*.out (57 MB) are kept on the desktop, not in git.

## Fits over t for 2T (12-29; `scripts/glueball_fit.py`, `glueball_meff_plot.py`, figure glueball_2T_meff.png)
Correlated one-state fits (combination of operators fixed, 140 jackknife blocks), m/sqrt(sigma) at a sqrt(sigma) = .269, .232, .186:
| t range | 0++ | 0++ continuum | 2++ | 2++ continuum |
|---|---|---|---|---|
| 1-2 | 3.66(18) 3.73(15) 3.89(16) | 4.10(34) | 5.61(29) 5.77(22) 5.25(15) | 4.86(39) |
| 1-6 | 3.71(19) 3.73(15) 3.87(13) | 4.01(30) | 5.64(30) 5.78(20) 5.19(14), chi2 12.2/4 | 4.67(38) |
| 2-6 | 3.41(47) 3.66(29) 4.01(32) | 4.56(74) | 4.66(76) 5.73(67) 5.68(38), chi2 10/3 | 6.48(99) |
Constant instead of linear, t 1-6: 0++ 3.79(9), chi2 .7/2; 2++ 5.42(11), chi2 6.2/2. Little gain from larger t: the noise is constant in t. Two-state fits (t 0-6) are not constrained.
OPEN: 2++ at .186, C(4), C(5) = .0218(42), .0145(42) lie above the fit (chi2 12.2/4, p = .016); same direction as the low 2++ at larger distance in the SU(3) groups.
