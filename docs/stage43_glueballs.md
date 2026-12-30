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
