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
