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
Sigma(72x3), T = 6 (12-29, LQ, 15 runs 18^3x6): chi .466, .735, .711, 1.271, 1.965 at s = .9774, .9894, 1.0016, 1.014, 1.0267; peak s_c 1.0242(12), b 5.921/5.931, SU(3) 5.894 (+.5 %). The peak sits at the upper edge of the range: no run on its far side, so s_c is preliminary (error too small, could move up). Runs at s = 1.04, 1.055 would settle it.
lenore: `stage41/queue_lenore2.sh` replaces queue_lenore.sh (starts in the free slots while stage 37 ends).
