# Stage 29: discrete action with short loops, tuned in its own ensemble (2026-12-24), group Sigma(36x3)

Goal: a pure discrete-link action with a scaling regime (equivalent plain SU(3) coupling b = 5.7-6.0 from Creutz ratios, before freezing).
Terms: plaquette, 1x2 rectangle, chair, parallelogram (all loops up to six links), each with functions Re, Re^2, Im^2, Re^3, delta(loop = 1) of Tr/3: 20 couplings.
Programs: `scripts/hfit.py` (one-link conditional fit), `src/looptune.cpp` (matches the averages of all terms in the action's own ensemble, Newton steps), `src/loopact.cpp` (simulation),
`scripts/tune_show.py`, `scripts/loopact_beq.py`. Targets: nearest elements h of full-theory configurations, 8^4, beta 5.7.

1. The full theory scales in h also at kappa 2.5 and 2: b = 5.69-5.73 from chi(2,2), 8^4, h plaquette .208 and .187 (kappa 3: .231).
2. Couplings from the one-link conditional fit (kappa 3), simulated: plaquette .11, freezes at 1.05 times the couplings. Not usable directly.
3. Plaquette functions only, tuned: (3.91, -2.6, .13, 1.18, .06) has plaquette .232 from hot starts; the -Re^2 term is what keeps it disordered. But chi(2,2) = 1.51(4) at scale 1, 1.19(1) at 1.2;
   frozen at 1.3 (hot starts). b < 4.5 throughout. Cold starts stay frozen at every scale from 1 up.
4. All loops up to six links: at kappa 3 and 2.5 the tuning runs into freezing. At kappa 2 it converges in three of six runs (no freezing in 60 iterations) and all matched averages agree with the full theory.
   Simulated on 8^4 with these couplings (hot): stable, plaquette .188-.189, but chi(2,2) = 1.08-1.13 where the full theory has .37: b < 4.5. At 1.02 times the couplings it freezes. Cold starts stay frozen.

Conclusion: matching all loops up to six links does not give scaling. The first loop that is not matched (2x2) is already wrong. The short-range one-link conditional of the exact action (stage 27/28) is not
captured by a sum of short single loops; larger loops or products are needed, or auxiliary variables. Not tested: loops of eight links, products of loops, the three larger groups.
Reflection positivity of the tuned couplings has not been checked.

## Larger groups and direct tuning (in progress, 12-24)
Same terms (loops up to six links), 8^4, hot starts, b from chi(2,2). Matching the full theory's short loops: Sigma(72x3) reaches 5.40 at 1.01 x the kappa 3.5 couplings (1.02 freezes); Sigma(216x3) 5.40 (kappa 4 targets). An early version of `looptune` used 20 sweeps for a 20x20 covariance; fixed (running average).
`scripts/loop_opt.py` lowers chi(2,2) directly at fixed estimated free-energy distance to the frozen state. Sigma(360x3), chi(2,2) by step: .763 .717 .655 .603 .524 .418 .319 (full theory .37).
Longer runs: step 6 freezes on 8^4 in all three copies; step 5 steady so far. Cold starts stay frozen at every coupling tested: equilibrium of the unfrozen phase not established. Limits set by the user: no auxiliary variables, no loops beyond six links.

## Sigma(360x3): scaling action with the unfrozen phase preferred over the frozen one
- Step 5.5 of the direct tuning: b = 5.74, 5.73 (2x2), 5.72, 5.72 (2x3), 8^4, 3000 sweeps, but metastable: free energy (`scripts/loop_fe.py`, 4^4) favours the frozen state by 1.8 per site, and on a lattice started half frozen (6^4) the frozen half takes over.
- `LO_MARGIN=1` in `loop_opt.py`: raises the free-energy distance at chi22 -> .37. Mostly penalties on loops equal to 1 (delta terms). Log `stage29/opt_mA.log`.
- Iteration 15 of that run, all couplings times s; b from 8^4 hot starts; last column: 6^4 lattice started half frozen

| s | b from 2x2 | b from 2x3 | half-frozen start |
|---|---|---|---|
| .90 | 5.617(3) | 5.621(4) | melts |
| .93 | 5.667(2) | 5.675(3) | melts |
| .96 | 5.698(3) | 5.703(5) | melts, same plaquette as hot start |
| 1.00 | 5.741(6) | 5.747(11) | not run (iteration 6 at 1.00: stuck) |

Open: other ordered states (crystals; delta penalties could favour them), window in b, 12^4, reflection positivity with these penalties, milder penalties.

## Reflection positive version (rectangle: linear term only, positive coupling)
Plane through sites: only the 1x2 rectangle with its long side in time crosses it (loop = Tr(A B^+), A above, B below, no link of the plane in it). Sufficient condition: the rectangle weight is a positive definite function on the group (`scripts/loop_rp.py`); the tuned rectangle functions above fail by about .2 % of the largest coefficient; exp(c Re Tr/3), c > 0, passes exactly, and all other couplings are free. This gives a positive two-step transfer matrix, not a single-step one.

Sigma(360x3), `stage29/opt_rpA.log` iteration 3 (couplings `stage29/rpA3.txt`), all couplings times s:

| s | b 2x2, 8^4 | b 2x3, 8^4 | 12^4 | half-frozen start, 6^4 |
|---|---|---|---|---|
| .96 | 5.633(3) | 5.623(4) | 5.634(1), 5.624(2) | melts |
| 1.00 | 5.777(4) | 5.763(4) | 5.779(2), 5.771(1) | melts |
| 1.03 | 5.883(3) | 5.865(4) | | melts |

Free energy at s = 1: 14.3 per site better than the frozen state. Slow cooling (3^4, 4^4; 12 runs): ordered states at best 24.94 per site against 27.73 (ln Z/V - ln|H| of the unfrozen state), entropy of the ordered state not counted; two lattices started in these states (6^4 from 3^4, 8^4 from 4^4) melt into the unfrozen state within 300 sweeps.
Sigma(216x3), same tuning (`opt_S648m.log`): chi22 .35 on 6^4 from iteration 5 on. Sigma(72x3) (`opt_S216m.log`): 1.13 -> .60 after 25 iterations, still falling.

Sigma(216x3), iteration 5 of `opt_S648m.log`, times s: b(2x2)/b(2x3) on 8^4: .96 5.629(2)/5.606(3), 1.00 5.741(6)/5.715(6), 1.04 5.814(5)/5.784(4). Seven lattices started in cooled ordered states (3^4, 4^4 tiled) melt. Half-frozen 6^4 lattices melt at .98, 1.00, 1.02, 1.04 (3000-6000 sweeps; barely moving in the first 2500). Rectangle linear and positive: reflection positive.
Sigma(72x3): `opt_S216p.log` reaches chi22 .36 but chi23 .23: the two give different b, not scaling. Sigma(36x3): stuck at chi22 1.3-1.5. Both restarted from matching with the positive rectangle (p29_t25.jobs).

## Sigma(72x3) and Sigma(36x3)
Two-stage tuning (`LO_BOTH`, `LO_D0`): distance to the frozen state above 1 first, then chi22 -> .37 and chi23 -> .32 together. Couplings `stage29/final_S216.txt` (iteration 20), `stage29/final_S108.txt` (iteration 21); rectangle linear and positive.

| group | s | b 2x2 | b 2x3 |
|---|---|---|---|
| Sigma(72x3) 8^4 | .96 / 1 / 1.04 | 5.600(2) / 5.688(3) / 5.763(4) | 5.607(5) / 5.701(5) / 5.781(4) |
| Sigma(72x3) 12^4 | 1 | 5.688(1) | 5.701(3) |
| Sigma(36x3) 8^4 | .96 / 1 | 5.494(4) / 5.667(6) | 5.522(5) / 5.700(9) |
| Sigma(36x3) 12^4 | 1 | 5.663(3) | 5.695(4) |

Sigma(72x3): free energy 16.8 per site better than the frozen state; six lattices started in cooled ordered states melt; half-frozen lattices do not move at s = .85 to 1.04 (pinned; the frozen half stays), so for this group the preference rests on the free energy.
Sigma(36x3): 13.5 per site better than the frozen state, but NOT passed: ordered states from cooling (rectangle average .50-.57, action within .8 per site of the unfrozen free energy before their entropy) do not melt, and hot starts at s = 1.04 drift into one of them. Next: these states as explicit competitors in the tuning (`LO_X`).

## Upper end of the windows (12^4, 900 sweeps, hot starts; 8^4 with 2600 sweeps agrees within .04 in b, no freezing)

| group | s | b 2x2 | b 2x3 |
|---|---|---|---|
| Sigma(360x3) | 1.06 / 1.10 | 5.973(2) / 6.084(5) | 5.952(4) / 6.051(6) |
| Sigma(216x3) | 1.08 / 1.14 | 5.925(6) / 6.055(8) | 5.883(5) / 5.981(9) |
| Sigma(72x3) | 1.08 / 1.14 | 5.833(2) / 5.901(6) | 5.856(3) / 5.927(9) |

The preference for the unfrozen phase (half-frozen starts, crystal melting) was tested at s <= 1.03 (Sigma(360x3)), 1.04 (Sigma(216x3)), 1 (Sigma(72x3), crystals and free energy; 1.04 free energy), not at these larger s.

## Sigma(36x3) with ordered states as competitors
`stage29/final2_S108.txt` (`opt_S108z.log` iteration 13), rectangle .35 linear, positive. 8^4 s = 1: b 5.655(11), 5.657(12); 12^4 5.646(9), 5.644(10); s = 1.03: 5.80(3), 5.79(3). The plaquette still creeps up from hot starts (.395 to .411 in 1000 sweeps). Free energy: 4.4 per site better than the frozen state; 1.9 to 3.1 better than the six ordered states computed (`scripts/crystal_fe.py`; residual degeneracy of the ordered states not counted). Crystal starts do not melt in 1500 sweeps. Long runs: p29_t30.jobs.

Long runs of Sigma(36x3) (`final2_S108.txt`, 8^4, 8300 sweeps): s = 1 level at plaquette .404-.408, b 5.67 (2x2 and 2x3); s = 1.015 level at .427, b 5.79; s = 1.03 and 1.05: hot starts order spontaneously (plaquette .46-.50) and stay ordered back at s = 1. Crystal starts do not melt at s = 1 nor .95 (24000 sweeps on 6^4).
CORRECTION: the crystal free energies above (unfrozen better by 1.9-3.1) are wrong by at least about 1.7: d(gap)/ds is only about -4.6, so the gap at s = 1 cannot exceed the one at 1.03 by more than .14, and there the ordered state wins. Likely reason: residual entropy of the ordered states, which the integral from s = infinity does not see. Preference for the unfrozen phase at s = 1 is not established. Next: spontaneously formed ordered states as competitors with gap set to about 0 (`comp2_S108.txt`, `opt_S108w.log`).

CORRECTION, Sigma(216x3): the cooled 4^4 state s1, annealed 1500 sweeps at s = 1.14 on 8^4 (plaquette .66), grows at s = 1.00-1.10 (to .69): the unfrozen phase at `final_S648.txt` is metastable against it. The earlier melting tests used poorly ordered starts and are not sufficient; stronger test (states annealed from s = 2 to 1.2, then s = 1) for all groups: p29_t35.jobs.

Sigma(36x3), third version `final3_S108.txt` (`opt_S108w.log` iteration 19; rectangle .226 linear): competitors = spontaneously formed ordered states with gap set to .1, raised to 2.5. All six 6^4 lattices started in ordered states of the previous action melt into the unfrozen state (.370, hot starts .367) within 3000 sweeps.

Stronger crystal test (cooled states annealed from s = 2 to 1.2, then s = 1, 2400 sweeps): Sigma(360x3) `rpA3.txt` and Sigma(72x3) `final_S216.txt`: all eight states melt within 300 sweeps. Sigma(36x3) `final3_S108.txt`: all four melting (.38-.41 at the end, unfrozen .37); fresh coolings of this action (10 states) end in the unfrozen state.
b of `final3_S108.txt`: 8^4 5.65(1) after 3000 sweeps (slow: 5.60 from the first 1100), 12^4 5.61 (1000 sweeps, still rising). It does not rise with s (1.05, 1.1: 5.65, 5.63): no window from one overall factor.
Running: `opt_S648w.log` (Sigma(216x3) against its ordered state, gap set to -1), `opt_S108h.log` (Sigma(36x3) towards b = 5.8 at constant gap).

## New candidates (strict checks running, no result yet)
`final2_S648.txt` = `opt_S648w.log` iteration 17 (gap 3.35 per site to the ordered state on the scale where that state was set to -1). `final4_S108.txt` = `opt_S108h.log` iteration 20 (gap 2.75; b about 5.77 from 2x2 and 5.73 from 2x3 in the tuning runs, short). Both: rectangle linear and positive. Checks from `scripts/battery2.py`: `p29_s648b.jobs` (desktop), `p29_s108d.jobs` (lenore).

Strong crystal test at the top of the windows (`p29_t36.jobs`, SE_*; one annealed 3^4 and one 4^4 crystal each, doubled lattices): Sigma(360x3) at s = 1.04, 1.08 and Sigma(72x3) at s = 1.07, 1.14: all eight reach a level plaquette within about 600 sweeps (.554, .570; .428, .445).

Strict checks of the new candidates: BOTH FAIL.
Sigma(216x3) `final2_S648.txt`: at s = 1 the unfrozen state holds from hot starts (b 5.733(4)/5.745(5) on 8^4, 5.737(1)/5.746(3) on 12^4) and the earlier ordered states melt within 600 sweeps, but six fresh coolings, annealed, end in another ordered state (plaquette .545-.551, still growing at s = 1), and hot starts at s = 1.06, 1.12 order. Next: that state as competitor (`comp2_S648.txt`, gap -.5; `opt_S648x.log`).
Sigma(36x3) `final4_S108.txt`: not equilibrated: hot starts .375 and rising after 5000 sweeps, fresh coolings .38-.40, older ordered starts .50-.55 and slowly falling. No b can be quoted. Long runs: `p29_s108e.jobs`.

Sigma(36x3) `final4_S108.txt`, 24000 sweeps on 8^4 (`p29_s108e.jobs`): starts do NOT agree. Hot .379-.387, coolings .390/.399, tuning configurations .408-.413; ordered starts on 6^4 still at .444-.476 after 60000 sweeps. The two ratios are inconsistent (b 5.63-5.90). Glassy; FAILS.
Sigma(216x3): `opt_S648x.log` reaches the target (chi22 .350, chi23 .290) with all known ordered states at 3.1 or more on the scale where the new one was set to -.5 at the start; `final3_S648.txt` = iteration 20, but its rectangle coupling is -.051 (not reflection positive), so the checks run on `final3p_S648.txt` = the same with that coupling set to 0 (positive): `p29_s648p.jobs` (desktop), `p29_s648q.jobs` (six more coolings, lenore).

## Sigma(36x3): the action of another group, rescaled
Actions of the other groups used unchanged for Sigma(36x3), 8^4, hot starts, 900 sweeps, b from 2x2 / 2x3 (`p29_s108f.jobs`, TX_*):
Sigma(72x3) action (`final_S216.txt`) times s: 1.12 5.599(2)/5.605(5), 1.16 5.656(3)/5.645(4), 1.20 5.711(6)/5.716(7), 1.25 5.757(6)/5.743(9): consistent ratios, rises with s. Sigma(360x3) action: at most about 5.72/5.66 (s = 1.2), falls beyond. Sigma(216x3) action: at most 5.42.
`final5_S108.txt` = 1.22 x `final_S216.txt` (rectangle linear and positive). Strict checks: `p29_s108g.jobs` (lenore).

Sigma(216x3) `final3p_S648.txt` (reflection positive), strict checks: b(2x2)/b(2x3) 8^4 5.784(2)/5.794(3), 12^4 5.780(2)/5.789(2) at s = 1; 5.827(5)/5.840(5), 12^4 5.816(3)/5.829(4) at s = 1.05, no ordering. Four earlier ordered states (three kinds of seeds, incl. those that beat the previous action) melt within 600 sweeps; twelve fresh coolings end in the unfrozen state (.476). Caveat: after the anneal to s = 1.2 the plaquette is only .503, so these twelve may have melted before s = 1; repeated with anneal to 1.5, plus half-frozen starts, free energy, s up to 1.2: `p29_s648r.jobs`.

Sigma(36x3) `final5_S108.txt` (1.22 x Sigma(72x3) action), strict checks: unfrozen state from hot starts b 5.724(3)/5.718(4) at s = .98, 5.779(4)/5.779(5) at s = 1 (8^4), 5.724(4)/5.723(4), 5.755(4)/5.747(5) (12^4, s = 1 still rising slightly); but six fresh coolings and five older ordered states stay ordered at s = 1 (plaquette .53-.55, growing), and 8^4 orders spontaneously at s = 1.04. Metastable: FAILS as it stands. Next: these ten states as competitors (`comp4_S108.txt`, gap -.5), `opt_S108k.log`, from this starting point.

Sigma(216x3) `final3p_S648.txt`, last checks (`p29_s648r.jobs`): PASS.
- Coolings annealed only to s = 1.5: all four sit at one level value .524 there, then settle at the unfrozen value at s = 1 (.476) and s = 1.1 (.490) within 600 sweeps. No ordered state of this action was found; whether .524 at s = 1.5 is the unfrozen state was not checked with hot starts there.
- Free energy: unfrozen better than the frozen state by 28 per site at s = 1, 30 at s = 1.1 (frozen side without excitations).
- Half-frozen 6^4 lattices do not move (.687-.694, 6000 sweeps, s = 1 to 1.1): pinned as for Sigma(72x3); preference over the frozen state rests on the free energy.
- Hot starts 8^4, b(2x2)/b(2x3): s = 1.1 5.852(4)/5.859(6), 1.15 5.891(4)/5.903(9), 1.2 5.922(7)/5.926(12), level. Crystal tests done at s <= 1.1, so the window tested against crystals is b = 5.78 to 5.85.

Sigma(36x3), tuning against the ordered states of the rescaled Sigma(72x3) action (`opt_S108k.log`; frozen state entered with a guessed distance 10, calculated value at iteration 25 is 6.7). Points along the path, negative rectangle couplings set to 0 (`p29_s108n.jobs`, `k<iteration>_S108.txt`; hot 8^4, three ordered seeds, one fresh cooling):
| iteration | hot plaquette | seeds / cooling at the end | b 2x2 / 2x3 |
|---|---|---|---|
| 6 | .479 | .477-.480 / .480 | 5.835(6) / 5.829(10) |
| 9 | .481 | .477-.482 / .480 | 5.731(5) / 5.744(7) |
| 13 | .479 | .477-.480 / .477 | 5.735(4) / 5.744(5) |
| 17 | .470 | .469-.473 / .466 | 5.711(5) / 5.711(5) |
| 21 | .457, rising | .454-.459 / .454 | 5.742(10) / 5.760(10) |
| 25 | .463, rising | .470-.484 / .484 | fails (starts disagree) |
Iterations 6 to 21 melt everything and all starts agree. `final6_S108.txt` = iteration 13 (rectangle .081, linear). Strict checks: `p29_s108q.jobs` (lenore), `p29_s108r.jobs` (desktop).

Sigma(36x3) `final6_S108.txt` (iteration 13), strict checks: b(2x2)/(2x3) 8^4: .96 5.685/5.693, 1 5.735(2)/5.743(4), 1.04 5.771/5.770, 1.08 5.790/5.788; 12^4: 5.671/5.677, 5.710/5.710, 5.742/5.742, 5.750/5.744. Ten fresh coolings melt, unfrozen 7.7 per site better than frozen. NOT PASSED: the older ordered state QX_b36_L4_s6 stays (.508). Lattices half this state, half unfrozen (HX_half*): melt at s = .96, both halves remain at 1 and 1.04: nearly balanced. The same state melts at iterations 6 and 9, not at 17 and 21. Checks of 6 and 9: `p29_k69.jobs`.
That state (and QX_b36_L3_s2) carried into the larger groups with `src/embed.cpp` (`p29_em.jobs`; directly at s = 1, and after 1200 sweeps at s = 1.5): melts for Sigma(360x3) and Sigma(216x3) in all cases; for Sigma(72x3) the strengthened 4^4 state stays at .49 (unfrozen .403). Continued at s = 1 it melts in two of four runs within 900 sweeps; one genuine half/half lattice melts at s = 1 and 1.07 and stays ordered at 1.14 (.478). Repeated with four genuine halves: `p29_hz.jobs`.

Side-by-side test for Sigma(72x3) repeated with four genuine half lattices per strength (HZ_*): all four melt at s = 1, 1.07 and 1.10 within 300-600 sweeps; at 1.14 three of four stay ordered (.467-.476, unfrozen .445). Window of `final_S216.txt` therefore s = 1 to 1.10, b = 5.69 to about 5.86 (interpolated between 1.08 and 1.14). The earlier top 1.14 is withdrawn.
Sigma(36x3) iteration 13, 6000 sweeps: at s = 1 two of four half lattices melt, two shrink slowly; at 1.04 the ordered part grows slowly: changeover just above s = 1; iteration 13 dropped.

## RESULT: all four SU(3) groups have a six-link action with a scaling regime (12-24, late)
Loops of at most six links, no auxiliary variables, rectangle linear with coupling >= 0 (site-reflection positive). Couplings `stage29/FINAL_<group>.txt`, all multiplied by s.

| group | source | window in s | b (2x2, 2x3) | ordered states melt |
|---|---|---|---|---|
| Sigma(36x3) | opt_S108k iteration 6 | .96-1.08 | 5.75/5.74 to 5.92/5.88 (12^4) | six at 1 and 1.04; at 1.08 slow but melting; 9 of 9 half lattices with the 4^4 state at 1, 1.04, 1.08 |
| Sigma(72x3) | final_S216 | 1-1.10 | 5.69/5.70 to about 5.86 | 12 of 12 half lattices up to 1.10; 1 of 4 at 1.14 |
| Sigma(216x3) | final3p_S648 | 1-1.20 | 5.78/5.79 to 5.92/5.93 (8^4 at 1.2) | all, incl. the 4^4 state at 1.1, 1.2 |
| Sigma(360x3) | rpA3 | 1-1.08 | 5.78 to 6.03/6.00 | all, incl. the 4^4 state at 1.04, 1.08 |

Iteration 9 of the Sigma(36x3) path (`k9_S108.txt`) passes the same tests (b 5.68 to 5.79 on 12^4). Data: `p29_k69.jobs`, `p29_hk.jobs`, `p29_top.jobs`.
Limits: "scaling" = both Creutz ratios give the same b, in the range where SU(3) itself scales (5.7-6.0); only two small ratios, 8^4 and 12^4. Ordered states: only those found by cooling on 3^4 and 4^4. Preference over the frozen state for Sigma(36x3), Sigma(72x3), Sigma(216x3) rests on the free energy (8.3, 16.8, 28 per site at s = 1). At s = .96 of Sigma(36x3) no ordered start was run with this action.
