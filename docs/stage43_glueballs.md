# Stage 43: glueballs with a fourth spacing and 4 x more statistics, SU(2) subgroups first (user, 12-30)
Chains in parts (`scripts/chain.sh`, can be interrupted), lists from `scripts/battery48.py`:
| group | present 3 spacings, 3 x more (chains) | core h | fourth spacing | core h |
|---|---|---|---|---|
| 2O | 28 at 18^4, 21 at 14^4, 21 at 12^4 | 139 | beta 2.6, 24^4, a sqrt(sigma) about .13 | 378 |
| 2I | same | 172 | beta 2.6, 24^4 | 472 |
| 2T | same | 433 | coarser (user: fine for 2T): s = .98, 12^4, about .33 | 56 |
Times from LQ (ms/sweep 12^4, 14^4, 18^4: 2O 106, 222, 581; 2I 131, 271, 720; 2T 18^4 1690). Longer thermalisation in the chain, no dropped blocks: one third less work than more copies of the old runs.
Smearing: 5, 14, 30 steps on 18^4 reaches a shorter physical distance than on the coarse lattices; test of 10,28,60 and 20,50,100 on identical lattices (2O, 18^4, LQ, `stage43/smear_test.sh`).
SU(3) groups: stage 41 (4-term action) gives four spacings for Sigma(72x3), Sigma(216x3), Sigma(360x3) already; statistics to be increased after the SU(2) groups.
2T: expected continuum errors at t >= 2: three spacings .11 (0++), .25 (2++); with .33 .08, .21; with s = 1.32 instead .07, .15 (491 core h); with both .05, .13. The finer point stays an option.
Volume test (user, 12-30): 2O, beta 2.42, 18^4 (L sqrt(sigma) 4.2) against 14^4 (3.3): 40 chains of 2 x 5000 sweeps, same smearing, `p48_vol.jobs`, LQ job gvol, first to start. All present boxes have L sqrt(sigma) 3.1-3.5; two flux loops weigh about 5.7 sqrt(sigma), close to 2++. The 24^4 runs wait for the result.
Smearing test (12-30, 4 runs of 1600 sweeps on identical lattices): no difference. 0++ C(1)^2/C(2) .826 / .824 / .814, t 1-2 mass 3.42 / 3.36 / 3.36 (all +- .21, fully correlated), 2++ .933 / .926 / .927 for 5,14,30 / 10,28,60 / 20,50,100. The excited states are not a matter of too little smearing; more smearing only costs time (459, 731, 1099 ms/sweep). Kept 5,14,30 (old and new runs can be combined), 8,24,50 for 24^4.
LQ jobs: g2Oold, g2Iold as soon as the T = 8 and glue2 jobs end (never more than 4 nodes), then g2Told and grest (2T coarse point, unfinished chains of 2O, 2I) with 7:50 limit, so after the maintenance.

## Volume test (12-30, 6:55 am): 2O, beta = 2.42, 14^4 against 18^4
40 runs each (14^4: 560 blocks; 18^4: 80 chain parts, 1600 blocks), errors between runs, `scripts/glueball_chain.py`.
| | 14^4 | 18^4 | difference |
|---|---|---|---|
| L sqrt(sigma) | 3.28 | 4.22 | |
| sqrt(sigma) | .2342(15) | .2343(13) | .0001(20) |
| 0++, C(1)/C(2) | 3.69(4) | 3.81(3) | +.12(5) |
| 0++, t = 2-6 | 3.56(9) | 3.74(7) | +.18(11) |
| 2++, C(1)/C(2) | 5.68(8) | 5.60(5) | -.08(9) |
| 2++, t = 2-6 | 5.98(28) | 5.42(14) | -.56(31) |

No effect on sqrt(sigma). 0++ may be 3-5 % low in the smaller box (2.4 and 1.6 standard deviations), 2++ is consistent; the high 2++ on 14^4 was mostly a fluctuation. All production boxes have nearly the same L sqrt(sigma) (3.1-3.5), so this enters the continuum values as a common shift of at most about 5 %.
(The first automatic copy of these files failed: rsync without -r.)

## 2I, first long chains (12-30, 8:54 am; job g2Iold ended at its time limit, the unfinished chains are in `p48_rest.jobs`)
Finished parts: 21 (12^4), 75 (14^4), 56 (18^4). Preliminary, errors between parts; "old" = earlier short runs, 6 blocks dropped.
| | sqrt(sigma) | 0++ t 2-6 | 0++ t 3-5 | 2++ t 2-6 |
|---|---|---|---|---|
| 14^4 2.43 new | .2392(12) | 3.67(8) | 3.54(20) | 5.65(17) |
| 14^4 old | .2380(16) | 3.52(9) | 3.57(31) | 5.11(27) |
| 18^4 2.51 new | .1799(9) | 3.79(6), chi2 10.9/3 | 3.46(11) | 5.64(8) |
| 18^4 old | .1774(12) | 3.98(10) | 4.15(19) | 5.43(17) |
On 18^4 the fit from t = 2 is bad (chi2 10.9/3): 0++ still falls from t = 2 to 3, so excited states are in the t = 2-6 value and at least part of the high continuum 0++ comes from them. New and old differ by 3 standard deviations at t = 3-5; decide with all chains.

## Continuum values with all data of 12-30, 10:30 am (`stage43/continuum_fits.txt`)
SU(2) groups (fits to C(2)..C(6), linear in a^2): 0++ 2T 4.56(74), 2O 4.05(18), 2I 4.01(12), common value 4.03(10), chi2 1.1/5 (SU(2) 3.78(7): +6.6 %, 2.0 sigma); 2++ 6.5(1.0), 5.03(37), 5.82(21), common 5.65(18), chi2 6.4/5 (5.45(11)). SU(3) groups (C(1)/C(2)): 0++ S108 4.1(9), S216 3.61(32), S648 3.54(46), S1080 3.55(18) (3.55(7)); 2++ 4.0(1.3), 5.33(43), 5.21(67), 5.38(22) (4.78(9); S1080 +2.5 sigma, C(1)/C(2) contains excited states).
Finite volume matters at this precision: all boxes have L sqrt(sigma) about 3.1-3.5, so a shift of 0++ by up to 5 % would go straight into the continuum value; and it goes up, away from SU(2).

CORRECTION on box sizes (from `continuum_points.json`): L sqrt(sigma) is 3.1-3.5 only for the SU(2) groups; SU(3) groups 3.3-4.1. It is not constant within a group: 2O 3.34, 3.28, 3.14 and 2I 3.46, 3.34, 3.22 from coarse to fine (2T 3.23, 3.25, 3.35), so a volume effect would be a shift plus a small tilt of the extrapolation.

Correlators of the two volumes compared directly with one fixed operator combination (`scripts/volume_correlators.py`, volume_correlators.png). 0++: C(1)..C(4) differ by chi2 5.9/4 (p = .21); single distances differ by 2.3, 2.3, 2.0, 1.5 sigma, but these are strongly correlated. 2++: C(1)..C(3) chi2 4.0/3 (p = .26). 18^4 cut into three parts with the statistics of 14^4: a m(2) of 0++ .835(28), .904(27), .874(32) against .830(22) on 14^4, so one third looks like 14^4. No significant volume effect; an effect of up to about 5 % in 0++ is not excluded. The queued long chains on 14^4 decide.

12-30, 12:25 pm: LQ came back early (12:15). Jobs grest and g2Oold ran together and shared 19 chains of 2O (same seeds, same files); grest was cancelled after 10 min, nothing finished was lost. New: grest2 (`p48_rest2.jobs`: 2T s = .98 and unfinished 2I), then g2Orest (`p48_2O_old.jobs`) after g2Oold and grest2 have ended.

Volume check with 2.7 times the 14^4 data (12-30, 1:50 pm; 48 new independent parts, 1520 blocks in all; 18^4 unchanged, 1600): sqrt(sigma) .2344(11) / .2343(13). 0++ C(1)/C(2) 3.72(4) / 3.81(4), fit t = 2-6 3.54(8) / 3.74(7) (+.20(11), 1.9 sigma); new 14^4 parts alone 3.73(5), 3.53(12), same as the old ones. Whole correlator C(1)..C(4): chi2 5.1/4 (p = .28). 2++ 5.62(5) / 5.60(6), fit 5.79(18) / 5.42(15), chi2 3.9/3. So the 0++ difference neither went away nor became significant: +2.4(1.5) % from C(1)/C(2), +5.6(3.2) % from the fit.

## Plateau masses, all spacings and boxes (12-30, 2 pm)
`scripts/plateaus.py` (-> stage43/plateaus.json, plateaus.txt), `scripts/plateau_plots.py` (-> plateau_SU2.png, plateau_SU3.png, plateau_eff_SU2.png, stage43/plateau_fits.txt; rules in its header). Two box classes, cut at L sqrt(sigma) = 3.65; both share the slope in a^2 (per action), so a box with one point has no slope of its own.
Continuum 0++ small / large box: 2T 4.61(70) / 5.7(1.4); 2O 4.09(21) / 4.30(23); 2I 3.81(21) / -; S108 6.4(2.3) / 4.5(2.3); S216 3.90(88) / 3.7(1.1); S648 3.7(1.1) / 3.7(1.2); S1080 3.79(42) / 3.65(71). 2++: 2T 6.8(1.5) / 8.5(3.1); 2O 5.28(25) / 4.95(38); 2I 5.89(20) / -; S108 8.5(4.3) / 10.9(4.8); S216 5.4(1.0) / 4.9(1.3); S648 7.1(1.3) / 6.8(1.2); S1080 4.00(92) / 3.5(1.4).
Large minus small box: 2O 0++ +.21(12), 2++ -.33(20); SU(3) groups consistent with 0, errors .4-.6. With plateaus the 0++ excess over SU(2) is no longer significant (2O +1.4, 2I +.1 sigma); the earlier 4.03(10) used t = 2 also on the finest lattices, where the effective mass still falls.
