# Stage 39: are all couplings of the six-link action needed? (12-29, running on the desktop, 10 jobs)
The 20 terms (4 shapes x Re, Re^2, Im^2, Re^3, delta) were a choice; no smaller set had been tested. Nonzero: 16 (S108, S216, S1080), 15 (S648), 13 (2T).
Correlations from existing runs (`scripts/reduce_load.py`, then `reduce_corr.py`, `reduce_fit.py`; Sigma(72x3), final action, 6^4, s = .95-1.15, 1500 measurements):
- Re^2, Re^3, delta of one shape: .98-1.00. Four eigenvectors of the 16 x 16 correlation matrix carry 94 %, seven 99 %.
- Part of the variance of S that a refit with k terms leaves: 27, 3.1, 1.4, .9, .65, .44 % for k = 1..6. All five plaquette functions alone: 29 %. 2T (100 measurements only): 10, 2.8, 1.8, .35, .08, .04 %.
- S648, S1080 not examined (too few measurements).
Reduced actions, refitted with the energy difference to the frozen state held fixed (rectangle > 0 in all):
| | terms | variance left | known ordered states, S - S(unfrozen) per site (full: -.04 -.01 .47 .13 .30) |
|---|---|---|---|
| T10 | Re, Re^2, Im^2 of plaquette, chair, parallelogram; Re of rectangle | .15 % | -.09 -.07 .39 .07 .25 |
| P6 | Re of all four; Re^2 of chair and parallelogram | .44 % | .01 .04 .50 .18 .35 |
| P4 | Re of plaquette, rectangle, chair; Re^2 of chair | .9 % | -.01 .01 .49 .15 .32 |
P4: S = s sum [ .7311 x_plaq + .2890 x_rect + 1.0335 x_chair - 1.0786 x_chair^2 ], x = Re Tr/3.
Caveat: the fit only sees the unfrozen phase and the states listed; other ordered states can appear.
Tests (`scripts/battery39.py`, 54 jobs, `p39_a_desk.jobs`): 12^4 ratios at s = .9-1.16, known ordered states, half ordered lattices, six fresh coolings per action. Compare with the full action, docs/stage36_retune.md.
Short trials (6^4, s = 1, 150 measurements, no errors computed), plaquette / chi22 / chi23: P4 .4526/.289/.229, P6 .4544/.270/.211, T10 .4562/.273/.219, full action .4563/.281/.227.

## Results (12-29, desktop; b from chi22 / chi23)
Sigma(72x3), 12^4: P4 .9 5.723/5.734, 1 5.890/5.903, 1.08 6.009/6.032, 1.16 6.102/6.108; P6 5.753/5.756, 5.940/5.954, 6.061/6.072, 6.160/6.164; T10 5.777/5.784, 5.942/5.956, 6.062/6.078, 6.153/6.153.
Known 4^4 state: melts at 1-1.16 for all; at 1.2 melts for P4, stays for P6 and T10. Known 3^4 state (1, 1.16) and half ordered lattices (1.08, 1.2) melt. Coolings: already melted on the ramp back (s = 2 to 1.2). P4 crystals held at 1.08 and 1.2 without a ramp: 12 of 12 melt.
Free energy, P4: unfrozen above frozen by 10.9 (s = 1), 11.8 (1.2) per site, same as the full action. P4 PASSES, window .9-1.16 at least.
P4 unchanged on the other groups, 8^4 (volume too small for b above about 6):
- Sigma(216x3): .9 5.91/5.92, 1 6.19/6.20, 1.1 6.39/6.38, 1.2 6.45/6.37, 1.3 6.64/6.56; known 4^4 state melts at 1, 1.2. Its own 16-term action saturated at 6.02.
- Sigma(360x3): .9 5.96/5.97, 1 6.25/6.24, 1.1 6.53/6.53, 1.2 6.75/6.77, 1.3 6.93/6.94; known 4^4 state melts at 1, 1.2.
- Sigma(36x3): .9 5.53/5.54, 1 5.76/5.75, 1.08 5.87/5.83, 1.16 5.90/5.84; ordered start melts slowly at 1, stays at 1.16. No finer than its present action.
12^4 and strict checks of S648, S1080: `scripts/battery39c.py`, `p39_c_desk.jobs`, running.

## 4-term action on Sigma(216x3) and Sigma(360x3): 12^4, one seed, 800 + 1700 sweeps (12-29, 3 pm; checks partly on LQ)
| s | S648 b (chi22 / chi23) | chi33 | | s | S1080 b | chi33 |
|---|---|---|---|---|---|---|
| .85 | 5.755(2)/5.758(1) | .2196(19) | | .8 | 5.410(2)/5.427(6) | .536(22) |
| .95 | 6.053(2)/6.059(3) | .1351(20) | | .9 | 5.950(2)/5.955(4) | .1535(18) |
| 1.03 | 6.248(4)/6.254(4) | .1099(11) | | 1.0 | 6.252(3)/6.254(6) | .1113(9) |
| 1.1 | 6.370(3)/6.357(2) | .1068(8) | | 1.1 | 6.513(5)/6.511(8) | .0957(10) |
| 1.17 | 6.512(5)/6.486(7) | .0973(9) | | | | |
S648: from s = 1.1 the two b differ by .013-.026 (3-4 sigma) and chi33 falls more slowly than between .95 and 1.03; safe window .85-1.03 (b 5.75-6.25).
Ordered states: fresh crystals held at s = 1, 1.17, 1.3 (S648) and 1, 1.2, 1.4 (S1080), no ramp: every completed hold melts (S648 6 crystals; S1080 6, s = 1.4 so far 3). Known 3^4 state (1.17; 1.2) and 4^4 state (1.3; 1.4) melt.
Free energy S648: unfrozen above frozen by 14.1 (.9), 14.6 (1), 15.1 (1.1), 15.7 (1.2) per site. S1080: running on LQ.
All remaining checks done (LQ): S1080 crystals melt at 1, 1.2, 1.4 (18 holds), S648 at 1, 1.17, 1.3 (18 holds). Free energy S1080: 15.6 (.9), 16.1 (1), 16.7 (1.1), 17.3 (1.2) per site for unfrozen. P4 PASSES for S648, S1080.
16-term action of S108 unchanged on S648 (`stage38/X_S648_*`), 12^4: .9 5.942/5.943, 1 6.171/6.176, 1.1 6.335/6.323, 1.2 6.461/6.412, 1.3 6.597/6.540; known 4^4 state melts at 1.1, 1.25, 1.4; four coolings melt at 1.1, 1.3. S1080's own action on S648: ratios differ by up to .07, not used.
