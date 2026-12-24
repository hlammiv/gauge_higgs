# Stage 17: second method for pure Sigma(360x3) (2026-12-23)
Question: the published freezing coupling is 3.935(5), measured on 2^4; our free-energy value is 4.0413 (8^4 and larger-volume limit). Is one of them wrong?

Finite-volume shift. On an L^4 torus the frozen phase contains every flat connection, D = |Hom(Z^4,H)|/|H| = 3258 copies in weight (ln D = 8.089), so
beta_eq(L) = beta_c - ln D/(L^4 Delta E). `ti_pure.py` expands about one vacuum, so its printed beta_c leaves this term out; below it is added by hand.

| lattice | free energy with ln D | flat histogram | published |
|---|---|---|---|
| 2^4 | 3.9278(1), 3 seeds | 3.9308(13) | 3.935(5) |
| 3^4 | 4.0174(1), 1 seed | 4.0245(43), only 1 of 7 seeds usable | - |

* 2^4: the two methods differ by .0030(13), 2.3 sigma. The shift itself is .120, so the count is confirmed to about 2.5 %.
* The published number is a 2^4 value and agrees with both. There is no disagreement with 4.0413.
* 3^4 is weak evidence: 2 of 7 flat-histogram seeds crossed between the phases after the weights were frozen, one of them only once (3.99(9)). The other five are not used.
* In both cases the flat histogram lies slightly higher (2.3 and 1.7 sigma). Not understood; it could be statistics.
* 4^4 flat-histogram runs: still tuning weights on lenore when this was written.
Files: stage17/ti_L*_s*.out, stage17/t_S1080_L2_*, stage17/m_S1080_L3_*; `scripts/h_muca_analyze.py`.

## Update (evening): the 2.3 sigma on 2^4 was statistics
14 new seeds, 8 million measurement sweeps each (16 times longer). Usable seeds were chosen by crossings alone, with the cut written down before any beta was computed (`scripts/h_muca_select.py`: >= 1000 crossings, in >= 15 of 20 blocks): 6 seeds.
Flat histogram 3.92778(46), free energy 3.9278(1): equal. Of the 8 other seeds the one with many crossings gives 3.92808(65), s12 (95 crossings) is 2.4 sigma high at 3.935(3), the others agree or have no usable error. The shift ln D/(16 Delta E) = .120 is confirmed to .4 %.
Correction: the first files t_S1080_L2_s{1,2,3} were run at b0 = 4.0, not 3.93 (output does not record b0); read correctly s1, s2 give 3.932, 3.926.
