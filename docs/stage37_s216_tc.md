# Stage 37: T_c / sqrt(sigma) of Sigma(72x3) with the new action (12-29, running)
Action `stage36/FINAL_S216.txt`, window s = .9-1.2. T = 6 (18^3 x 6, s = .94-.99, expected near .965) and T = 8 (24^3 x 8, s = 1.04-1.11, expected near 1.08); tension with glueball loops on 14^4 (s = .95, .98) and 18^4 (s = 1.06, 1.09). Jobs `p37_a_{lenore,loranne}.jobs`; files are named S216n to keep them apart from the old action.

## Partial results (12-29, 7 pm; 24 of 49 lenore and 4 of 10 loranne runs)
- T = 6 (one copy at .94-.975): peak s_c = .9662(23), b 5.894/5.901 (SU(3): 5.8941).
- T = 8 (18 of 20 runs, hot starts): chi still rising at the largest strength 1.11 (b 6.088), <|P|> .005-.007 everywhere: NO peak inside the range, s_c >= 1.11 or hot starts stay confined. b(s) flattens there (6.066 at 1.08, 6.124 at 1.16), so b is a poor guide to s_c. Needs s = 1.13-1.17.
- Tension 18^4 (3 copies, first 6 of 20 blocks dropped): .2054(73) at 1.06, .1927(59) at 1.09. At T_c/sqrt(sigma) = .646 the T = 8 transition would be at sqrt(sigma) = .1935.
- The 4-term runs of this group at T = 8 (s = 1.089-1.158, stage 41) are centred by the same b argument: same risk.
2T glueballs at s = 1.24 (18^4, LQ, 10 runs, GB_SKIP=6): sqrt(sigma) .1860(30), 0++ d1 3.89(16), d2 3.97(33); 2++ d1 5.25(15), d2 5.40(35). Continuum, linear in a^2 sigma, three spacings: 0++ 4.10(34) / 4.56(73), 2++ 4.86(39) / 5.92(97).

## All 59 hot-start runs finished (12-30, 3:35 am) - replaces the T = 6 number above
**T = 6 (3 copies, 3000 measurements each, histories from `scripts/poly_hist.py`): no usable s_c yet.** .94 and .955 stay confined; .965 and .975 move between both phases (.975 copy 2 deconfined throughout); at .99 copy 1 is deconfined, copies 2 and 3 start confined and switch once, late. The chi maximum at .989-.990 (upper edge of the range, same for 10, 30 and 50 % dropped) comes from those two switches and is not the transition. The earlier s_c = .9662(23) came from one copy at .94-.975 and is withdrawn. From the histories s_c lies between .955 and .99. Needed: deconfined starts at .965-.99.

**T = 8:** hot starts at 1.04-1.11 mostly confined with slow drift; 16 runs with deconfined starts (1.06, 1.075, 1.09, 1.11) are on LQ.

**Tension and glueballs** (sqrt(sigma) from distance 1 / 2, all blocks; masses / sqrt(sigma) from C(1)/C(2), first 6 blocks of each run dropped, so they still contain excited states):

| lattice | s | sqrt(sigma) d1 | d2 | 0++ | 2++ |
|---|---|---|---|---|---|
| 14^4 | .95 | .2764(19) | .2797(57) | 3.22(14) | 4.84(20) |
| 14^4 | .98 | .2514(19) | .2507(41) | 3.19(16) | 4.65(18) |
| 18^4 | 1.06 | .2091(24) | .2079(48) | 3.54(30) | 5.08(31) |
| 18^4 | 1.09 | .1959(22) | .1939(40) | 3.30(21) | 5.47(32) |
