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
