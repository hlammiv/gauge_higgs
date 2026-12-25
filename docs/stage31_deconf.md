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

## Reference values, checked 12-25
Lucini, Teper, Wenger, hep-lat/0307017 (compilation with own results), infinite volume, Wilson action: SU(2) T = 4, 5, 6: 2.2986(6), 2.37136(54), 2.4271(17); SU(3): 5.69236(15), 5.8000(5), 5.8941(12). Also SU(3) T = 6: 5.89410(11) (Francis et al., arXiv:1503.05652), SU(2) T = 6: 2.4265(30) in older tables (e.g. hep-lat/9306011).

## Starts from both sides (`p31_d/f_*.jobs`; b from 2x2, interpolated)
Sigma(36x3): T = 4 confined at s .92 (b 5.673), deconfined at .93 (5.690) from both starts. T = 5: confined at .97 (5.765), deconfined at 1.02 (5.834) from both; at 1 (5.806) each start keeps its phase for 13500 sweeps.
Sigma(36x3), T = 6: deconfined starts relax to the confined phase at s = .98 and 1 (5.785, 5.806); at 1.02 (5.834) the deconfined start keeps |P| .045 for 8400 sweeps, hot starts at 1.05, 1.08 rise slowly. Not settled, possibly low against 5.894 (`p31_g_desk.jobs`).
Sigma(216x3): T = 4 confined at .90 (5.688), deconfined at .94 (5.729). T = 5: confined at 1 (5.780), moves between both at 1.03 (5.802), deconfined at 1.06 (5.824). T = 6: confined at 1.15 (5.876), deconfined at 1.2 (5.902).
2I, T = 6 with the longer runs: 2.437(3).

## Update 12-25 afternoon
Sigma(360x3), T = 6: |P| .019, .036, .056, .068 at b 5.878, 5.894, 5.910, 5.925: transition about 5.88-5.91 (the susceptibility at s = 1.07 comes from slowly ordering hot starts, not used).
16^3 x 4: 2I 2.305(3), 2O 2.303(3); 2T between 2.290 and 2.301.
Sigma(36x3), T = 5: hot start at s .99 (b 5.792) goes to the deconfined phase; at .98 (5.779) both phases persist; .97 confined. Transition about 5.765-5.79, i.e. .2-.6 % below 5.800. With T = 6 possibly at or below 5.83, the deviation may grow. Check first: the b table of this group comes from 12^4 hot starts with 1000 + 800 sweeps; longer runs from two starts: `p31_h_lenore.jobs`.
