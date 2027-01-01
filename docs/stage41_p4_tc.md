# Stage 41: T_c / sqrt(sigma) with the 4-term action (12-29, queued on lenore behind stage 37)
Action stage39/P4.txt unchanged for Sigma(216x3), Sigma(360x3), Sigma(72x3) (in this order; files S648p, S1080p, S216p). 12^4 map b(s): `stage41/M_*.out` + stage 39; strengths from it by `scripts/battery41.py` around b_c(T = 6) = 5.894, b_c(8) = 6.0625 (known SU(3) values are used only to place the runs).
| | S648 | S1080 | S216 |
|---|---|---|---|
| T = 6, centre s | .8925 | .8827 | 1.0016 |
| T = 8, centre s | .9529 | .9338 | 1.1216 |
Per group: 18^3x6 (5 s, 3 copies), 24^3x8 (5 s, 4 copies), tension + glueballs 14^4, 18^4 (2 s each, 6 copies): 59 jobs, 177 in all, `p41_a_lenore.jobs`. Estimate 2.5 days on 26 cores.
The 27 jobs of S648 at T = 6 (18^3x6 and 14^4) run on the desktop, 10 at a time (`p41_a_desk.jobs`), the other 150 on lenore.
T = 6 runs of S1080 and S216 (18^3x6, 15 each; 14^4, 25 each with 6000 / 9000 measured sweeps instead of 12 with 15000) moved to LQ, one node each (`p41_S1080_lq.jobs`, `p41_S216_lq.jobs`, Slurm 1451219, 1451220, after the S108 tuning jobs). Lenore keeps the 96 runs at T = 8.

## Results
Sigma(72x3), T = 6 (12-29, LQ, 15 runs 18^3x6, tension 14^4 25 runs). FIRST READING WRONG: with all data the chi peak was at s = 1.0242 (b 5.921/5.931). The histories (`scripts/poly_hist.py`) show that all runs at 1.014 and 1.0267 start confined (hot start), switch to the deconfined phase within the first 40 % and stay: the switch itself makes the large chi. With the first 30, 40, 50, 60 % dropped (PF_SKIP) the peak is at 1.0103(17) each time, b 5.903/5.915 (SU(3) 5.894, +.2 %). Between 1.0016 (confined) and 1.014 (deconfined) there was no run.
sqrt(sigma) 14^4: s = .9864 .2674(42), 1.0171 .2350(30) (distance 2). T_c/sqrt(sigma) = .689(9) at distance 2, .680(6) at distance 1; .66 to .70 over the whole bracket 1.0016-1.014. SU(3) at T = 6: .6388(32). About 7 % high. Same sign as the old action at T = 5 (+5 %).
Glueballs 14^4 (GB_SKIP=6): s = .9864 0++ 3.16(16), 2++ 4.79(17); 1.0171 0++ 3.33(17), 2++ 5.12(18).
Runs added at the transition on lenore (`p44_lenore.jobs`, replace p43 at 1.04, 1.055, stopped after 40 min): s = 1.006, 1.01, two from deconfined lattices (c1, c2), one hot (r4).
The other groups are similar: Sigma(360x3) and Sigma(216x3), T = 6, both still running, switch at s about .883-.895 and .893-.899. T = 8 of the 16-term action of Sigma(72x3): several hot starts (1.075 r4, 1.09 r2, r4, 1.11 r3, r4) rise slowly from .004 to .012-.018 in 8000 sweeps: chains too short for hot starts, the transition can be LOWER than the peak search says (1.075-1.11, not above 1.11).
lenore: `stage41/queue_lenore4.sh` replaces the earlier ones.

Changes 12-29 evening (`scripts/battery45.py`, `stage41/queue_lenore5.sh`): (a) T = 8 of all three groups: third and fourth copy (30 of 60 runs) start from deconfined lattices instead of hot; small lattices sd_* (12^3 x 8, s = 1.2, 1.03, 1.02) repeated. (b) T = 5 for Sigma(72x3): 15^3 x 5 at s = .92, .935, .95, .965, .98, two hot, two deconfined starts, tension 12^4 at .935, .965 (6 each); placed with b_c(5) = 5.80 and the offset seen at T = 6. Third point for the a^2 extrapolation.
At finite a there is no reason for T_c/sqrt(sigma) to agree with the Wilson action: compare only the continuum value (SU(3) .646(3)).

Sigma(360x3), T = 6 (12-29, LQ; job hit its 7 h limit, 2713-2975 of 3000 measurements kept per run, tension 25 of 25 done). Runs move between both phases at .8827, .8886. chi peak: all data .8886(12), first 10 % dropped .8882(13), 30 % .8867(17), 50 % .8859(7). Quoted: s_c = .8867(20), b 5.903/5.906. Analysis copy with only complete lines: stage41/cut.
sqrt(sigma) 14^4: s = .8753 .2854(43), .89 .2560(30) (distance 2), .2868(15), .2604(15) (distance 1).
Glueballs 14^4 (GB_SKIP=6): .8753 0++ 3.27(12), 2++ 4.87(16); .89 0++ 3.38(12), 2++ 4.96(14).
T_c/sqrt(sigma) = .635(11) (distance 2), .626(9) (distance 1) at T = 6.
Joint fit of both actions with one common continuum value (`scripts/glueball_plot_S1080.py`): 0++ 3.69(24), chi2 .7/2; 2++ 5.29(34), chi2 6.3/2 (all of it from the 16-term points).

12-30, 1:45 am: Sigma(72x3), T = 6, three runs at s = 1.01: all deconfined, also the hot one. With 1.0016 confined: s_c = 1.0053, bracket 1.0016-1.01, quoted 1.005(3), b 5.897/5.909; T_c/sqrt(sigma) = .675(12) (was .689(9) from s_c = 1.0103). Runs at 1.006 still going.
Sigma(216x3), T = 6, 14 of 15 runs: s_c = .896(2) (first 10 / 30 / 50 % dropped: .8981, .8959, .8963), b 5.900/5.905. Tension 14^4 running on the desktop.

12-30, 2:35 am: Sigma(72x3), T = 6, runs at 1.006 done (two deconfined starts stay deconfined, the hot one confined for 60 % of the run, then deconfined). chi peak s_c = 1.0045 for 40 and 50 % dropped, quoted 1.0045(25), b 5.896/5.908, T_c/sqrt(sigma) = .673(10). Final for T = 6.

12-30, 4:50 am: Sigma(72x3), **T = 5 final** (20 runs 15^3x5, half from deconfined starts; both kinds move between the phases at .935 and agree elsewhere, except the first 10-20 % of the hot runs at .98). First 30 % dropped: s_c = .9370(34), b 5.785/5.797 (SU(3) 5.800), inside the range. sqrt(sigma) 12^4: .935 .3185(30) / .3114(92), .965 .2874(33) / .2886(77) (distance 1 / 2). T_c/sqrt(sigma) = .646(20) (distance 2), .632(9) (distance 1), finite a.

## T = 8, runs from LQ (12-30, 5:35 am; 24^3x8, half from deconfined starts)
**Sigma(72x3), 4-term action, complete (20 runs): no transition up to s = 1.158.** All runs, also those from deconfined lattices, have <|P|> .006-.008; chi has no usable maximum (reported "peak" 1.089-1.105 is one slow run each). sqrt(sigma) 18^4 (distance 1 / 2): 1.1008 .1988(21) / .2077(46), 1.144 .1959(28) / .2005(52). The lattice spacing falls much more slowly than at stronger coupling: d ln(sqrt sigma)/ds = -.8 to -.3 here, -4 between .986 and 1.017. s_c > 1.158, so T_c/sqrt(sigma) > about .62. Whether larger s still gets finer is not known (b was mapped only to s = 1.16). Only T = 5 and 6 so far: linear in a^2 gives .735(56), not a useful continuum value.
Glueballs 18^4 (C(1)/C(2), all blocks): 1.1008 0++ 3.39(19), 2++ 4.67(25); 1.144 3.14(25), 4.76(27).

**Sigma(72x3), 16-term action (stage 37 + 16 runs with deconfined starts, 36 runs):** <|P|> grows from s = 1.075 on, runs at 1.09 (c1, c2) and 1.11 (c3) reach .02; peak s_c = 1.097(24) (30 % dropped). With sqrt(sigma) .2079(48) at 1.06, .1939(40) at 1.09 (extrapolated .189 at 1.097): T_c/sqrt(sigma) = .66(4), preliminary.

**Sigma(360x3), 4-term action, first half (550 of 1100 measurements per run):** runs move between the phases at .9338-.9467; peak s_c = .938(9) (30 % dropped; .936, .939 for 10, 50 %). sqrt(sigma) 18^4 (distance 2) .9259 .2226(59), .9418 .2026(40), at .938 .207(5): T_c/sqrt(sigma) = .60(4), preliminary; the second half runs on lenore.
Glueballs 18^4: .9259 0++ 3.19(17), 2++ 4.87(24); .9418 3.94(26), 4.74(23).

12-30, afternoon: LQ job t8b216 (`p49_S216_lq.jobs`, 38 runs on one node, starts after the maintenance): Sigma(72x3), 4-term action beyond the old range: tension 18^4 at s = 1.2, 1.25, 1.3 (6 each) and T = 8 at 1.18, 1.2, 1.225, 1.25, 1.3 (two hot, two deconfined starts each). Question: does a still fall above s = 1.16, and is the T = 8 transition there?

12-30, 3:25 pm: **Sigma(216x3), 4-term action, T = 6 final**: tension 14^4 complete (6 runs each, first 6 blocks dropped, distance 2): .8843 .2827(48), .9009 .2564(50). s_c = .896(2) (peak .8977, .8972, .8959 with 0, 10, 50 % dropped). T_c/sqrt(sigma) = .631(12) (finite a). One spacing with this action so far, so the continuum value is still the one of the 16-term action until T = 8 (lenore, tonight).
Glueballs 14^4, C(2)/C(3) type fits t = 2-4: .8843 0++ 3.15(23), 2++ 5.21(33); .9009 3.38(9), 5.73(42).
12-30, 5:20 pm, PARTIAL (runs not finished): Sigma(216x3) T = 8: peak s_c = .959 (.9606 the last finished s), sqrt(sigma) 18^4 (3 of 6 runs) .9434 .2091(45), .9626 .1994(40): T_c/sqrt(sigma) about .62(3). Sigma(72x3) T = 8 at s = 1.18-1.3: no clean transition, chains drift between .003 and .02 (one at 1.225 to .034). Sigma(360x3) unchanged.
12-30, 6:50 pm: **Sigma(72x3), 4-term action beyond s = 1.16, complete (38 of 38 runs).** sqrt(sigma) 18^4, distance 1 / 2, six runs each: 1.2 .1909(24) / .1979(43), 1.25 .1838(23) / .1915(40), 1.3 .1962(31) / .2138(62). With the earlier 1.1008 .2077(46), 1.144 .2005(52): the lattice spacing has a shallow minimum near s = 1.25, a sqrt(sigma) about .19, and does not get finer. The effective masses rise slightly with distance at every s (long autocorrelations; errors may be too small).
T = 8, s = 1.18-1.3 (4 runs each, 1625 measurements): no transition; chains drift between .003 and .035 with no order in s, hot and deconfined starts alike. A transition at T_c/sqrt(sigma) = .646 needs a sqrt(sigma) = .193, i.e. exactly the minimum: T = 8 only touches the transition. No T = 8 value can be quoted; usable range of this action for Sigma(72x3): T <= 6.
12-30, 7:10 pm: **Sigma(216x3), 4-term action, T = 8: all 20 runs done** (2000 measurements each). Peak s_c .9587 with 18 runs-in-progress reading, now .9684 / .9669 with 30 / 50 % dropped (last strength is the edge of the range); chains move between both phases at .9529-.9684. Quoted s_c = .965(8), not closed from above. sqrt(sigma) 18^4 (first 6 of 12 runs, distance 2): .9434 .2091(45), .9626 .1994(40), at s_c .198(4). **T_c/sqrt(sigma) = .631(18)**, preliminary; T = 6 .631(12).
12-30, 7:25 pm: 8 more T = 8 runs of Sigma(216x3) at s = .9763, .985 (`p52_lenore.jobs`) to close the transition from above; they start as lenore cores become free.

12-31, noon: **Sigma(360x3), 4-term action, T = 8, all 20 runs**: chi .106 .089 .301 .480 .745 at s = .9212 .9275 .9338 .9402 .9467, still rising at the edge; the .60(4) of the first half is withdrawn. Extrapolation (`scripts/poly_predict.py`: <|P|>(T/Tc) of 18^3x6 fitted to the 24^3x8 points, free s_c and normalisation): s_c about .948 (+.003 -.006), 95 % below about .963 (assumes the same curve at T = 6 and 8; 4 runs per s).
sqrt(sigma) 18^4, 12 runs (distance 2): .9259 .2125(48), .9418 .1996(40); at .948 .192(3): T_c/sqrt(sigma) about .650, 1 sigma .63-.67, preliminary. 12 more runs at s = .953, .960, .967 (user approved; `p66_lenore.jobs`, lenore, queue_lenore8.sh, started 12:01).
`scripts/poly_fss.py` now joins _p1/_p2 parts.

12-31, 7 pm: **Sigma(216x3), 4-term action, T = 8 with the 8 runs at s = .9763, .985 (28 runs)**. chi .080 .248 .619 .556 .920 .992 1.516 at s = .9378 ... .985: still largest at the edge, but the chains there do not move between the phases any more, so chi only reflects the starts: at .9763 and .985 both deconfined starts stay deconfined for all 8000 sweeps, the hot starts stay confined (one goes over at .9763, one is rising at the end at .985). Share of the time with |P| > .015 (first 20 % dropped, 4 runs each): 0, .03, .20, .25, .44, .75, .55. Chains change phase in both directions at .9529-.9684; at .9453 the deconfined starts fall back.
Transition between .953 and .985, half of the time in each phase at about **s_c = .970(10)** (before: .965(8), open from above). a sqrt(sigma) there from the 18^4 tensions (.9434 .2091(45), .9626 .1994(40), straight line .0074 beyond the last one): .196(6). **T_c/sqrt(sigma) = .64(2)** at T = 8; T = 6 .631(12); known SU(3) .646(3). A sharper value needs chains long enough to change phase at .97-.985, not more strengths.
