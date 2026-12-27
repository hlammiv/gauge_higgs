# Stage 32: T_c / sqrt(sigma) for all seven groups (12-26), no conversion to b
String tension: `loopact` with OC_TOR on 10^4, 12^4, 14^4, `scripts/torelon.py` (summary `stage32/torelon_summary.txt`; m = sigma L - pi/(3L)). Transition strengths s_c: susceptibility peaks (`scripts/poly_fss.py`, stage31 + stage32 runs, largest volume); Sigma(36x3), Sigma(216x3) and Sigma(360x3) T = 6 set by hand from hot and deconfined starts. `scripts/tc_sigma.py` moves sqrt(sigma) to s_c with the group's own slope and compares with Lucini-Teper-Wenger (hep-lat/0307017).

Effective mass at time distance 1 has the smaller error but can contain excited states (it can only raise the mass); distance 2 is the main result.

```
2T     T 4 s_c 0.955(0.004)  t=1: 0.693(0.012)  +1.6 % +0.9 sigma   t=2: 0.703(0.019)  +3.0 % +1.0 sigma   known 0.6818
2T     T 6 s_c 1.093(0.005)  t=1: 0.701(0.012)  +0.2 % +0.1 sigma   t=2: 0.709(0.016)  +1.3 % +0.6 sigma   known 0.6994
2O     T 4 s_c 2.298(0.0035)  t=1: 0.694(0.010)  +1.7 % +1.1 sigma   t=2: 0.716(0.021)  +5.0 % +1.6 sigma   known 0.6818
2O     T 6 s_c 2.4133(0.004)  t=1: 0.687(0.010)  -1.7 % -1.0 sigma   t=2: 0.695(0.012)  -0.7 % -0.4 sigma   known 0.6994
2I     T 4 s_c 2.3027(0.0025)  t=1: 0.688(0.009)  +0.9 % +0.7 sigma   t=2: 0.705(0.017)  +3.4 % +1.4 sigma   known 0.6818
2I     T 6 s_c 2.4317(0.007)  t=1: 0.704(0.016)  +0.7 % +0.3 sigma   t=2: 0.705(0.017)  +0.8 % +0.3 sigma   known 0.6994
S108   T 4 s_c 0.925(0.005)  t=1: 0.598(0.020)  -5.0 % -1.6 sigma   t=2: 0.601(0.068)  -4.6 % -0.4 sigma   known 0.6296
S108   T 5 s_c 0.985(0.008)  t=1: 0.651(0.024)  +2.2 % +0.6 sigma   t=2: 0.679(0.035)  +6.5 % +1.2 sigma   known 0.637
S108   T 6 s_c 1.02(0.01)  t=1: 0.619(0.025)  -3.0 % -0.8 sigma   t=2: 0.623(0.030)  -2.4 % -0.5 sigma   known 0.6388
S216   T 4 s_c 1.0(0.0015)  t=1: 0.621(0.008)  -1.4 % -1.0 sigma   t=2: 0.639(0.027)  +1.5 % +0.4 sigma   known 0.6296
S216   T 5 s_c 1.0645(0.002)  t=1: 0.669(0.007)  +5.0 % +4.2 sigma   t=2: 0.670(0.011)  +5.2 % +2.8 sigma   known 0.637
S648   T 4 s_c 0.92(0.01)  t=1: 0.637(0.013)  +1.2 % +0.6 sigma   t=2: 0.635(0.030)  +0.8 % +0.2 sigma   known 0.6296
S648   T 5 s_c 1.03(0.02)  t=1: 0.617(0.020)  -3.1 % -1.0 sigma   t=2: 0.607(0.024)  -4.7 % -1.2 sigma   known 0.637
S648   T 6 s_c 1.22(0.025)  t=1: 0.665(0.023)  +4.1 % +1.1 sigma   t=2: 0.669(0.029)  +4.7 % +1.0 sigma   known 0.6388
S1080  T 4 s_c 0.9785(0.001)  t=1: 0.607(0.008)  -3.7 % -2.6 sigma   t=2: 0.612(0.031)  -2.8 % -0.6 sigma   known 0.6296
S1080  T 5 s_c 1.008(0.0015)  t=1: 0.620(0.008)  -2.6 % -2.0 sigma   t=2: 0.636(0.013)  -0.2 % -0.1 sigma   known 0.637
S1080  T 6 s_c 1.036(0.004)  t=1: 0.624(0.017)  -2.3 % -0.9 sigma   t=2: 0.623(0.016)  -2.5 % -0.9 sigma   known 0.6388
t=1: chi2 40.2 / 17, mean deviation +0.0(0.4) %
t=2: chi2 19.8 / 17, mean deviation +1.4(0.7) %
```

s_c by hand: Sigma(36x3) T = 4: .92 confined, .93 deconfined from both starts; T = 5: .97 confined, .98 both, .99 deconfined; T = 6: 1.01 confined, 1.02 near, 1.03 deconfined. Sigma(216x3) T = 4: .91 confined, .92 moves between both, .93 deconfined; T = 5: 1.0 confined, 1.03 moves between both, 1.06 deconfined; T = 6: see below. Sigma(360x3) T = 6: 1.03 confined, 1.035 both, 1.04 deconfined.

Result (final runs included, 12-26 evening): agreement with SU(2), SU(3) over all 17 points at distance 2: chi2 19.8, mean deviation +1.4(.7) %. At distance 1: mean 0.0(.4) %, chi2 40, more than statistics allow, mostly Sigma(72x3) T = 5.
Sigma(72x3), T = 5: with twice the 12^4 runs and four 14^4 runs at s = 1.0645 (sqrt(sigma) .2966(91), 12^4 .3044(46) at 1.06) the ratio is +5.2 % high (2.8 errors; first pass +7 %). Not a volume effect of the tension; probably a real deviation of a few per cent.
Sigma(216x3), T = 6: new runs (14000 sweeps, two starting lattices): 1.2 confined twice; 1.22 one in each phase; 1.25 one in each phase. So the transition is at 1.2-1.25 (used: 1.22(25), upper end not bounded), above the earlier 1.20, b about 5.95 (table extended beyond 1.2), about 1 % above 5.894, and AT OR ABOVE THE TOP OF THE TESTED WINDOW (s = 1-1.20). Plaquettes of the runs in the two phases agree, no sign of freezing at 1.25, but the ordered-state tests were not done there.
Points with nearly equal tension are merged before the slope is taken (`merge` in tc_sigma.py).

Caveats: s_c from one volume each (no extrapolation to infinite volume); reference values share their error between groups; transitions of the two slow groups are brackets, not peaks.

Bug found on the way: smearing sums of discrete links can be exactly singular, the projection then gave NaN or huge numbers. Fixed (such a link is left unsmeared); damaged blocks of the older runs are dropped (22 of 40 for 2T 10^4, 16 of 80 and 11 of 120 for Sigma(36x3), 4 of 80 for 2T 14^4, 1 of 80 for Sigma(72x3) 12^4).
