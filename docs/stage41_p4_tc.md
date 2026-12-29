# Stage 41: T_c / sqrt(sigma) with the 4-term action (12-29, queued on lenore behind stage 37)
Action stage39/P4.txt unchanged for Sigma(216x3), Sigma(360x3), Sigma(72x3) (in this order; files S648p, S1080p, S216p). 12^4 map b(s): `stage41/M_*.out` + stage 39; strengths from it by `scripts/battery41.py` around b_c(T = 6) = 5.894, b_c(8) = 6.0625 (known SU(3) values are used only to place the runs).
| | S648 | S1080 | S216 |
|---|---|---|---|
| T = 6, centre s | .8925 | .8827 | 1.0016 |
| T = 8, centre s | .9529 | .9338 | 1.1216 |
Per group: 18^3x6 (5 s, 3 copies), 24^3x8 (5 s, 4 copies), tension + glueballs 14^4, 18^4 (2 s each, 6 copies): 59 jobs, 177 in all, `p41_a_lenore.jobs`. Estimate 2.5 days on 26 cores.
The 27 jobs of S648 at T = 6 (18^3x6 and 14^4) run on the desktop, 10 at a time (`p41_a_desk.jobs`), the other 150 on lenore.
