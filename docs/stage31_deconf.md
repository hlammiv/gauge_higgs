# Stage 31: deconfinement test (12-25), first pass
`loopact` on L^3 x T with OC_POLY; `scripts/poly_fss.py` (susceptibility peak of |P|, all strengths combined, b from 12^4 runs at T = 0). Known SU(N) values in the script are from memory: check before quoting. 4000 sweeps (2O, 2I 8000), one volume per T, hot starts.
| group | T | peak at b (2x2) | known | diff |
|---|---|---|---|---|
| 2T | 4 / 6 | 2.297(4) / 2.453(4), halves of the T = 6 runs disagree | 2.299 / 2.427 | -.1 % / +1.1 % |
| 2O | 4 / 6 | 2.303(3) / 2.426(3) | | +.2 % / 0 % |
| 2I | 4 / 6 | 2.314(9) / 2.436(7) | | +.7 % / +.4 % |
| Sigma(72x3) | 4 / 5 | 5.695(34) / 5.821(3) | 5.692 / 5.80 | 0 % / +.4 % |
| Sigma(360x3) | 5 | 5.842 (error not resolved) | 5.80 | +.7 % |
| Sigma(360x3) | 6 | peak at or above the last point 6.00, not located | 5.894 | |
Sigma(36x3) and Sigma(216x3): NO transition seen (|P| about .01 at every strength, T = 5 up to b 5.86 / 5.82, T = 6 up to 5.92 / 5.91). The peaks the script prints for them are noise. chi(3,3) agrees with the two smaller ratios up to about b 5.85-5.9 for both. Decisive: T = 4, where they must be deconfined (`p31_c_*.jobs`).

## Second pass (first 40 % of every run dropped, `PF_SKIP=.4`)
T = 4: Sigma(36x3) deconfined at s >= .94, confined at .90; Sigma(216x3) deconfined at s >= .95, confined at .85-.90. So the first pass missed them only because hot starts need thousands of sweeps to order.
| group | T | peak at b (2x2) | known | diff |
|---|---|---|---|---|
| 2T | 4 / 6 | 2.296(3) / 2.416 | 2.299 / 2.427 | -.1 / -.4 % |
| 2O (first pass) | 4 / 6 | 2.303(3) / 2.426(3) | | +.2 / 0 % |
| 2I | 4 / 6 | 2.321(3) / 2.438(3) | | +1.0 / +.5 % |
| Sigma(72x3) | 4 / 5 | 5.687(5) / 5.807(25) | 5.692 / 5.80 | -.1 / +.1 % |
| Sigma(360x3) | 4 / 5 | 5.698(8) / 5.804(6) | 5.692 / 5.80 | +.1 / +.1 % |
| Sigma(360x3) | 6 | |P| jumps between b 5.845 and 5.941 (.008, .039, .071 at 5.845, 5.894, 5.941); peak position not reliable | 5.894 | |
| Sigma(216x3) | 4 | between 5.69 and 5.74 | 5.692 | |
| Sigma(36x3) | 4 | between 5.64 and 5.71 | 5.692 | |
T = 5, 6 for the last two: not equilibrated. Runs from deconfined starts (small lattices repeated) and long hot starts: `p31_d_*.jobs`.
