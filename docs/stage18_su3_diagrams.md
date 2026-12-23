# Stage 18: phase diagrams of Sigma(36x3), Sigma(72x3), Sigma(216x3) (2026-12-23)
Figure: phase_diagram_scaling.png (`scripts/phase_figure2.py`). Analysis: `scripts/stage18_analyze.py`.

**Freezing line at small kappa, 6^4 only** (free energies; gap between the phases measured where beta_c is more than 1 % from beta*; errors do not contain a finite-size shift):
| kappa | S36x3 | S72x3 | S216x3 |
|---|---|---|---|
| 2 | 12.951 +- 0.110 | - | - |
| 2.5 | 7.782 +- 0.027 | 10.611 +- 0.058 | 12.495 +- 0.117 |
| 3 | 6.077 +- 0.013 | 7.551 +- 0.025 | 8.928 +- 0.057 |
| 3.5 | 5.289 +- 0.003 | 6.080 +- 0.015 | 7.232 +- 0.035 |
| 4 | 4.816 +- 0.002 | 5.302 +- 0.002 | 6.255 +- 0.004 |
| 5 | 4.162 +- 0.001 | 4.476 +- 0.001 | 5.239 +- 0.002 |
| 6 | 3.740 +- 0.001 | 3.999 +- 0.001 | 4.768 +- 0.002 |

beta0 = 22 for the smallest kappa (spline through 25 nodes per group), else the beta0 of stage 15 (joint fit with the stage-15 values). The single-unit beta_c printed by ti_betac.py is wrong here by up to .6 and more and is not used.
**beta = infinity end** (spin model, half-ordered starts, 6^4 and 8^4; errors are interval half-widths): 1.48(2), 1.625(25), 1.58(2). Strongly first order. Values of E near .27 in some 8^4 runs were unsettled half-ordered starts: hot, cold and half-ordered 6^4 runs with layer profiles show only two states.
**Scaling** (12^4 Wilson loops, chi(2,2) matched to plain SU(3)): the equivalent coupling differs from beta by at most .042 (kappa 2-4, beta 5.5-6.1), so scaling sets in at beta 5.7-6.0 as in plain SU(3).
**Three regimes become two** where the freezing line crosses beta = 6.0-5.7: kappa = 3.0-3.2, 3.5-3.7, 4.2-4.5 (Sigma(360x3): about 5). Above that kappa the theory goes from strong coupling directly into the frozen phase.
Not measured: the line between the smallest kappa above and the beta = infinity end (straight connection in the figure); finite-size shift at kappa < 8.
