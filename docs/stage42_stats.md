# Stage 42: Sigma(72x3) at T = 8, larger strengths; 2T glueballs with 4 x statistics (12-29, queued)
1. lenore, behind stage 41 (`stage42/queue_lenore.sh`, `p42_a_lenore.jobs`), CHANGED 12-29 evening: 16 runs 24^3 x 8 of the 16-term action at s = 1.06, 1.075, 1.09, 1.11 (four each) from deconfined lattices (12^3 x 8 at s = 1.2, repeated periodically) instead of hot starts at larger s: the finished hot runs at 1.075-1.11 drift slowly towards deconfinement.
2. Desktop, behind stage 41 (`stage42/queue_desk.sh`, `p42_g_desk.jobs`), 14 at a time (raised from 10, 4.5 MB per job): 2T glueballs, 30 more runs at each of 18^4 s = 1.24, 14^4 s = 1.1, 12^4 s = 1.03 (runs r11-r40, new seeds, otherwise identical to the first 10). About 200 core hours. Errors should halve. Question to settle: 2++ at 18^4, C(4), C(5) about 3 sigma above the one-state fit (docs/stage35_glueball.md). Judge it first with the NEW runs alone, then combined.
3. Desktop, directly after the 2T runs (`p42_g2_desk.jobs`): the same for 2O (18^4 2.5, 14^4 2.42, 12^4 2.37) and 2I (2.51, 2.43, 2.37), 180 runs, about 140 core hours. The first 10 runs of the 18^4 points are on loranne (stage 38). The SU(3) groups wait: the 4-term runs of stage 41 also measure glueballs.
4. Desktop, after 2O and 2I (`p42_g3_desk.jobs`, appended to `p42_g2_desk.jobs`): Sigma(36x3), present action: 40 runs 12^4 at s = .95 (new, a sqrt(sigma) about .355), 30 more each at 12^4 .98 and 14^4 1.02. About 145 core hours; expected continuum errors .39 (0++), .53 (2++) instead of 1.4, 2.1.

## Rebalanced 12-29, 10:40 pm (user's yes): T = 8 to LQ before the maintenance (Wed 9 am to Thu noon)
- LQ now, one node each, 7:50 limit: 1452232 t8a216 (`p46_S216_lq.jobs`: Sigma(72x3) 4-term, 20 runs 24^3x8 with 6500 instead of 8000 sweeps, 12 tension runs 18^4 with 4500 instead of 5000; 8 of the 16-term deconfined starts), 1452233 t8a1080 (`p46_S1080_lq.jobs`: Sigma(360x3), part 1 of 2 with 2200 / 1700 sweeps, lattices *_p1.cfg saved; the other 8 of the 16-term runs). Outputs of the 16-term runs are in stage41 there.
- lenore: `stage41/queue_lenore6.sh`, first `p47_first.jobs` (T = 5 and the last three T = 6 runs of Sigma(72x3)), then `p47_main.jobs` (Sigma(216x3) T = 8, then part 2 of Sigma(360x3): 5800 / 3300 sweeps, each waits for its *_p1.cfg from LQ). The separate stage 42 queue on lenore is stopped (its runs are on LQ). Part 1 and 2 have to be joined for `poly_fss.py`.
- LQ, one after the other as soon as the T = 6 job of Sigma(360x3) has ended: 1452242 g2O2I (180 runs), 1452243 gS108 (100 runs); what does not start before the maintenance stays queued. The same runs are still at the end of the desktop's list as a fall-back: remove there (`p42_g2_desk.jobs`) once they are done on LQ.

## 2O, 2I glueballs with 4 x statistics (12-30, LQ, 1452242 done; `scripts/glueball_points.py`, `glueball_trange.py`, numbers stage42/points.txt)
40 runs at 12^4, 14^4, 31 at 18^4 (9 of the first ten 18^4 runs of each group still on loranne).
| a sqrt(sigma) | 2O .278 | .234 | .1745 | 2I .290 | .238 | .1774 |
|---|---|---|---|---|---|---|
| 0++ C(1)/C(2) | 3.58(7) | 3.70(6) | 3.97(6) | 3.49(7) | 3.66(6) | 4.03(6) |
| 0++ fit t 2-6 | 3.28(14) | 3.56(12) | 3.78(9) | 3.59(17) | 3.52(12) | 3.98(10) |
| 2++ C(1)/C(2) | 5.68(12) | 5.68(9) | 5.67(7) | 5.48(13) | 5.48(8) | 5.67(7) |
| 2++ fit t 2-6 | 5.87(62) | 5.99(31) | 5.42(13) | 4.77(41) | 5.10(25) | 5.41(15) |
Now visible: C(1)/C(2) contains excited states, more so on fine lattices (one lattice step is a shorter physical distance): t 1-4 fits chi2 7.6/2, 5.5/2, 5.2/2 at 18^4, and the value drops by up to .2-.3 from t >= 2. This bends the C(1)/C(2) extrapolation UPWARDS (continuum 0++ 4.27(7), both groups; SU(2) 3.78(7)). Use t >= 2 from now on.
t >= 2, both groups together: 0++ 4.14(13), chi2 6.2/4; 2++ 5.56(24), chi2 7.5/4. SU(2) 3.78(7), 5.45(11); the published points on the same a range give 3.79(9), 5.40(13) with the same line. 0++ is 2.4 combined errors (9 %) high. 2O and 2I use the plain Wilson action, so equal a can be compared directly here: mean deviation 0++ +1.9(1.3) %, 2++ -.6(1.6) % (chi2 13.9/6 for 0++: scatter larger than errors).
Same caution for all continuum values quoted so far from C(1)/C(2) (2T, SU(3) groups).
All three groups with one common continuum value (`scripts/glueball_plot_su2.py`, own slope for the 2T action), t >= 2: 0++ 4.16(12), chi2 6.9/6; 2++ 5.60(23), chi2 8.8/6.

## 12-30: second half of the finest S1080 and S648 points; errors between runs
The LQ job glue2 reached its 7 h 20 min limit with the 20 S1080 runs (18^4, s = 1.087, part 2) 93-96 % done; the program prints correlators only at the end. The correlators were taken out of memory snapshots (gcore, 1 min before the limit) with `scripts/core_glueball.py`: 18 or 19 complete blocks of 20 for all 20 runs, 377 in all. They are in `stage40/G_S1080_18_1.087_r*_p2.out` (first comment line copied from p1; second one says recovered). No final lattice exists for these runs. Checks: equal-time matrices symmetric, counters 50 per block, masses agree with part 1. S648 part 2 finished normally.

`scripts/glueball_chain.py`: jackknife over the 20 independent runs. Errors are larger than from blocks by (string correlator, distance 2) 1.4 for S1080 and 1.8 for S648: memory longer than 200 sweeps. Same ratio for the other points (expected 1 +- 1/sqrt(2 runs)): 2O and 2I 0.94-1.28 (fine), 2T .7-1, S1080 14^4 1.2, S216 14^4 1.1, S108 14^4 1.6, S648 14^4 1.7, P4 tension runs .95-1.6. Quoted errors of S108 and S648 on 14^4 and finer are too small by that factor.

Masses / sqrt(sigma), fits t = 2-6, errors between runs (part 1 without its first 6 blocks):
| | sqrt(sigma) | 0++ | 2++ |
|---|---|---|---|
| S1080 18^4 1.087, both parts | .1988(27) | 3.33(17) | 5.06(30) |
| part 1 / part 2 | .1969(45) / .2003(26) | 3.44(34) / 3.20(13) | 5.04(60) / 5.11(18) |
| S648 16^4 1.3, both parts | .2319(66) | 3.67(35) | 4.72(39) |
| part 1 / part 2 | .232(14) / .2319(54) | 4.85(77) / 3.40(31) | 6.47(1.14) / 4.10(43) |
SU(3) continuum: 3.55(7), 4.78(9). The earlier S648 value 5.75(35) (part 1, C(1)/C(2), block errors) was a fluctuation with too small an error.

## 12-30: Sigma(36x3) glueballs, 40 runs at each of three spacings (LQ gS108 finished; desktop copy of these runs removed from the list)
`scripts/glueball_chain.py "<globs>" <skip> files`: jackknife over runs, C(1)/C(2), first 10 of 20 blocks dropped, because sqrt(sigma) and 0++ still move between 6 and 10 (hot starts; therm 800):
| s | sqrt(sigma) | 0++ | 2++ |
|---|---|---|---|
| .95 (12^4) | .341(19) | 3.21(29) | 5.67(59) |
| .98 (12^4) | .295(13) | 3.58(28) | 5.13(44) |
| 1.02 (14^4) | .270(10) | 3.47(31) | 5.03(34) |

Linear in a^2 sigma: 0++ 4.1(9), 2++ 4.0(1.3), chi2 below 1; SU(3) 3.55(7), 4.78(9). Agrees, but only a 25-35 % test: spacings .27-.34 are close together and errors between runs are 1.4-1.5 times those between blocks. Fits t = 2-6 have no more information (errors .6-1.1).

12-31: Sigma(36x3), sqrt(sigma) (distance 2) from the campaign: 13^4 s = 1.02 .2767(122), 12^4 s = .98 .3121(94), 14^4 s = 1.06 .2975(158); larger boxes too noisy (14^4 .98 .366(96), 16^4 1.02 .315(45), 17^4 none). With the older .268(13) at 1.02: .272(9), T_c/sqrt(sigma) at T = 6 .61(3) (s_c = 1.02(1) contributes half).
