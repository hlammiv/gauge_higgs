# Stage 18: phase diagrams of Sigma(36x3), Sigma(72x3), Sigma(216x3) (2026-12-23)
Figure: phase_diagram_scaling.png (`scripts/phase_figure2.py`). Analysis: `scripts/stage18_analyze.py` (LL=8 for 8^4).

**Freezing line at small kappa, 6^4 and 8^4** (free energies; the figure uses 8^4; stage19/ holds the 8^4 runs):
| kappa | 36x3, 6^4 | 36x3, 8^4 | 72x3, 6^4 | 72x3, 8^4 | 216x3, 6^4 | 216x3, 8^4 |
|---|---|---|---|---|---|---|
| 2 | 12.819 +- 0.115 | 12.591 +- 0.078 | - | - | - | - |
| 2.5 | 7.793 +- 0.027 | 7.793 +- 0.021 | 10.639 +- 0.059 | 10.570 +- 0.029 | 12.442 +- 0.117 | 12.461 +- 0.039 |
| 3 | 6.078 +- 0.013 | 6.079 +- 0.009 | 7.551 +- 0.025 | 7.517 +- 0.012 | 8.945 +- 0.057 | 8.961 +- 0.016 |
| 3.5 | 5.289 +- 0.003 | 5.289 +- 0.002 | 6.080 +- 0.015 | 6.075 +- 0.007 | 7.237 +- 0.035 | 7.247 +- 0.010 |
| 4 | 4.816 +- 0.002 | 4.816 +- 0.001 | 5.302 +- 0.002 | 5.304 +- 0.001 | 6.256 +- 0.004 | 6.258 +- 0.003 |
| 5 | 4.162 +- 0.001 | 4.162 +- 0.001 | 4.476 +- 0.001 | 4.478 +- 0.001 | 5.239 +- 0.002 | 5.238 +- 0.001 |
| 6 | 3.740 +- 0.001 | 3.740 +- 0.001 | 3.999 +- 0.001 | 4.001 +- 0.001 | 4.768 +- 0.002 | 4.767 +- 0.001 |

chi2 of the differences 8.5 for 19 pairs; no finite-size shift seen.
**Integration error found and fixed.** For beta_c above about 6 the integral over beta crosses the sharp SU(3) crossover near 5.6, which 24 Gauss nodes do not resolve. At kappa = 2 this faked a 4 sigma difference between the lattices (12.95 vs 12.46). Now a dense kappa = 0 curve (su3curve/, step .05) is integrated at the shifted coupling read off at the nodes (`scripts/beta_integral.py`). Sigma(360x3) corrected as well: kappa = 2: 33.8 -> 33.0, 2.5: 15.9 -> 15.8, 3: 10.86 -> 10.84, 3.5: 8.559 -> 8.536, 4: 7.191 -> 7.196. Points at kappa >= 5 and all kappa -> infinity results are unaffected (beta_c < 6).

beta0 = 22 for the smallest kappa (spline through 25 nodes per group), else the beta0 of stage 15 (joint fit with the stage-15 values). The single-unit beta_c printed by ti_betac.py is wrong here by up to .6 and more and is not used.
**beta = infinity end** (spin model, half-ordered starts, 6^4 and 8^4; errors are interval half-widths): 1.48(2), 1.625(25), 1.58(2). Strongly first order. Values of E near .27 in some 8^4 runs were unsettled half-ordered starts: hot, cold and half-ordered 6^4 runs with layer profiles show only two states.
**Scaling** (12^4 Wilson loops, chi(2,2) matched to plain SU(3)): the equivalent coupling differs from beta by at most .042 (kappa 2-4, beta 5.5-6.1), so scaling sets in at beta 5.7-6.0 as in plain SU(3).
**Three regimes become two** where the freezing line crosses beta = 6.0-5.7: kappa = 3.0-3.2, 3.5-3.7, 4.2-4.5 (Sigma(360x3): about 5). Above that kappa the theory goes from strong coupling directly into the frozen phase.
Not measured: the line between the smallest kappa above and the beta = infinity end (straight connection in the figure).
