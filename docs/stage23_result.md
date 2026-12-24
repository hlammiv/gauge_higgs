# Stage 23: phase diagram of the leading-order discrete action, Sigma(360x3) (2026-12-24)
Figure: phase_diagram_LO_S1080.png (`scripts/heff_figure.py`). Plan: docs/stage23_plan.md. Action: docs/effective_H_action.md.
**1. Freezing line** (`heff_betac.py`, stage23/line.txt; statistical errors; last column: full Higgs model)
| kappa | 6^4 | 8^4 | Higgs model |
|---|---|---|---|
| 40 | 4.1283(0.0001) | 4.1284(0.0001) | 4.1305 |
| 20 | 4.2211(0.0001) | 4.2210(0.0001) | 4.2306 |
| 12 | 4.3549(0.0001) | 4.3547(0.0001) | 4.3885 |
| 8 | 4.5415(0.0001) | 4.5412(0.0001) | 4.6687 |
| 6 | 4.7559(0.0001) | 4.7561(0.0001) | 5.1573 |
| 5 | 4.9555(0.0002) | 4.9556(0.0002) | 5.7686 |
| 4.5 | 5.1085(0.0003) | 5.1087(0.0003) | 6.344 |
| 4 | 5.3336(0.0005) | 5.3341(0.0005) | 7.196 |
| 3.75 | 5.5022(0.0010) | 5.5041(0.0008) |  |
| 3.5 | 5.7698(0.0027) | 5.7768(0.0023) | 8.536 |
| 3.35 | 6.0006(0.0053) | 6.0337(0.0085) |  |
| 3.25 | 6.2694(0.0207) | 6.3810(0.0163) |  |

kappa >= 3.75: 6^4 and 8^4 agree within .002. kappa = 3.35 and 3.25 differ by 3.3 and 4 sigma (.03, .11): larger volume shift near the end of the wedge, where the two free energies are nearly parallel; use |8^4 - 6^4| as error there.
beta_c is more than .05 from b* at kappa = 3.35 and 3.25 (.07, .12) and .053 at 3.5: by rule 1 these should be rerun at the new b*. Not done.
**2. Scaling** (12^4, two seeds, stage23/loops.txt): chi(2,2) and chi(2,3) give the same equivalent SU(3) coupling b_eq within about .05. b_eq = 5.7 and 6.0 at beta = 5.55, 5.79 (kappa 3.5), 5.54, 5.78 (3.25), 5.52, 5.76 (3), 5.46, 5.70 (2.5). The line cuts this off for kappa above 3.5 to 3.7.
b_eq is larger than beta. Values near 7.0 are at the end of the SU(3) table. chi(3,3), named in the plan, was not looked at.
**3. End of the wedge** (4^4, `heff_wedge.py`): F_ord - F_dis has its minimum at beta ~ 7.2-7.4: +.32 at kappa = 3.1, -.04 at 3.2. The frozen phase ends at kappa ~ 3.2.
**4. Large-beta edge** (4^4, `heff_wedge2.py`, stage23/edge4.txt): kappa = 3.3, 3.4, 3.8, 4.2, 5.0 at beta = 9, 10, 12, 14, 18.7. Beyond it a large-beta disordered phase wins (plaquette disordered, negative action): the staple^2 term grows as beta^2. An artifact of the truncation; the Higgs model freezes there.
Approximate: time correlations are as long as the runs. The first script gives wrong crossings for kappa >= 3.3 at large beta, because hot starts froze on the way; the second path avoids the frozen phase.
**All seven groups and the final large-beta boundaries: docs/stage25_result.md. The edge in 4 is superseded.**
**Limits:** S_eff describes the Higgs model only at large kappa; at kappa ~ 3 the scaling is a property of this discrete action. Whether the confined (scaling) region and the large-beta disordered phase are separated by a transition is open; first look below. One group only.

**6^4 repeat of 3 and 4** (stage23/edge6.txt; the figure uses it): min F_ord - F_dis = +.30 at kappa 3.1, -.06 at 3.2 (4^4: +.32, -.04). Edge at beta 9, 10, 12, 14: kappa 3.30, 3.42, 3.78, 4.19 (4^4: 3.30, 3.44, 3.79, 4.17); kappa = 5: beta 18.45 (18.70). No visible volume shift.

**5. Confined region against the large-beta disordered phase: first look** (hot starts at kappa = 2.9, stage23/wedge; no dedicated runs). a and x change smoothly, no jump, and 4^4 and 6^4 agree. a has a shallow minimum, 2.63-2.65 at beta 8.5-9, and rises to 2.92 at 14. Around beta 8.5-9.5 on 6^4 the time correlation rises from about 5 to 40-90 sweeps and stays long beyond. The Polyakov loop on 6^4 peaks at .19 (beta 8-8.5) and falls to .03 at 14. So: no sign of a strong first-order transition; a crossover, a continuous or a weak first-order transition are all possible. Deciding needs susceptibilities on 6^4, 8^4, 12^4 at fixed kappa. Against the frozen phase the boundary is first order.

**6. Correction: the large-beta region was not equilibrated** (4^4 time histories, `HE_TS`, stage24/stag/ts_*). kappa = 1.5: at beta = 6 and 6.5 the run is stationary at once (x = 4.75, 5.08). At beta = 7, one step up, x stays near 5.8 for a while and then grows to 8.3 (hot) and 8.1 (cold) in 7000 sweeps, still rising. Same growth at kappa = 2, beta = 8 (5.1 to 6.9). kappa = 2.9, beta = 9: a drifts from 2.73 to 2.14-2.25, x from 4.5 to 5.3-5.5. kappa = 1.5, beta = 9: slow drift only.
So a state with much larger staple^2 term takes over beyond a sharp onset, between beta 6.5 and 7 at kappa = 1.5: looks like a first-order transition with slow nucleation. The hot-start runs of a few hundred to a few thousand sweeps at large beta sat in a metastable (supercooled) state. Consequences:
- "Disordered" and "no jump" in 4 and 5 describe that metastable state, not equilibrium.
- F_dis at large beta is not the free energy of the stable state. The stable one is lower, so the frozen region ends at smaller beta than the edge drawn. The 4^4/6^4 agreement of the edge does not test this.
- The freezing line for beta <= 6.4 and the scaling measurements at beta <= 6.5 do not rest on these runs; the end of the wedge (beta ~ 7.4, kappa ~ 3.2) needs a check.
Plaquette structure factors at the 16 corner momenta (`HE_STAG`, 4^4) are of order 1, not of order V = 256: no staggered pattern of the plaquette. The structure of the new state is unknown.

**7. The large-beta state is a flux crystal** (stage 25, `HE_RAMP`, `HE_STRUCT`, `scripts/heff_ground.py`, `scripts/heff_phase.py`). Annealed on 4^4, six runs end in the same state: every plaquette in the order-5 class (trace 1.618), a = 2.764, x = 8.98; same a and x from kappa = .8 to 5 at large beta. Ordered, first-order boundary with the disordered phase.
Disordered -> crystal, 6^4, F_crystal = 3 ln|H| + b1 a - b2 x: beta = 4.40, 4.67, 4.96, 5.31 at kappa = .8, 1.01, 1.24, 1.54. Crystal/frozen from equal energies: beta = 2.77 (kappa - .593).
Low-kappa scaling (12^4, stage24): at kappa = 1 and 1.25 chi(2,2) and chi(2,3) give different b_eq (5.92 against 6.5 at kappa 1.25, beta 5.25), chi(2,3) even turns negative at kappa = 1: no SU(3) scaling there.
