# Stage 25: phase diagrams of the leading-order discrete action, all seven groups (2026-12-24)
Figure: phase_diagram_LO_all.png (`scripts/heff_figure_all.py`). Action: docs/effective_H_action.md. Sigma(360x3) first pass and corrections: docs/stage23_result.md.

## Phases
- **Confined** (disordered). In units kappa/c0 (c0 = C_F dG/C2) the action is the same function for all groups of one SU(N), so the disordered phase, including scaling, depends on the group only through its size corrections.
- **Frozen** (plaquettes near 1).
- **Flux crystals** at large beta: nearly every plaquette in one or two fixed classes. Not in the full Higgs theory: they win only where the truncated action is negative, which the full action cannot be. 2O and 2I first jump into a fluctuating flux-rich state, then crystallise.

## Summary (kappa in the units of the Higgs model)
```
SU(2) onset 2.2/5.7: kappa/c0, beta, chi23-chi22 in b_eq: 2.60:2.07(+0.22) 3.40:2.07(+0.05) 4.20:2.10(+0.01) 5.39:2.13(+0.00) 7.00:2.15(-0.00) 7.73:2.16(-0.00) 10.67:2.17(-0.00) 11.56:2.18(-0.00)
SU(2) onset 2.3/6.0: kappa/c0, beta, chi23-chi22 in b_eq: 2.60:2.23(+0.52) 3.40:2.16(+0.11) 4.20:2.18(+0.02) 5.39:2.22(+0.00) 7.00:2.24(-0.00) 7.73:2.25(-0.00) 9.60:2.26(-0.00) 10.67:2.26(-0.00) 11.56:2.27(-0.00) 17.78:2.29(-0.00)
SU(3) onset 2.2/5.7: kappa/c0, beta, chi23-chi22 in b_eq: 1.69:4.96(+0.80) 2.11:5.07(+0.24) 2.53:5.18(+0.11) 2.60:5.22(+0.10) 3.38:5.35(+0.03) 3.40:5.39(+0.02) 4.20:5.48(-0.00) 4.22:5.46(+0.00) 4.89:5.48(-0.01) 5.06:5.52(-0.01) 5.48:5.54(-0.00) 5.91:5.55(-0.01)
SU(3) onset 2.3/6.0: kappa/c0, beta, chi23-chi22 in b_eq: 2.11:5.36(+0.90) 2.53:5.41(+0.33) 3.38:5.57(+0.08) 3.40:5.63(+0.06) 4.20:5.70(+0.01) 4.22:5.70(+0.01) 4.89:5.67(-0.01) 5.06:5.77(-0.01) 5.48:5.78(-0.01) 5.91:5.79(-0.01)
2T: frozen phase ends at kappa 1.55, beta 3.95; crystal/frozen beta = 2.667 (kappa - 0.1875); scaling: kappa 0.64 to 23.08
2O: frozen phase ends at kappa 1.5, beta 6.2; crystal/frozen beta = 4.125 (kappa - 0.1125); scaling: kappa 0.38 to infinity
2I: frozen phase ends at kappa 1.2, beta 11.7; crystal/frozen beta = 9.333 (kappa - 0.0536); scaling: kappa 0.18 to infinity
Σ(36×3): frozen phase ends at kappa 4.25, beta 4.55; crystal/frozen beta = 1.538 (kappa - 1.3333); scaling: none: disordered region ends before the onset
Σ(72×3): frozen phase ends at kappa 3.12, beta 5.28; crystal/frozen beta = 2.307 (kappa - 0.8889); scaling: none: disordered region ends before the onset
Σ(216×3): frozen phase ends at kappa 3.3, beta 5.69; crystal/frozen beta = 2.065 (kappa - 0.7111); scaling: kappa 2.81 to 3.47
Σ(360×3): frozen phase ends at kappa 3.19, beta 7.19; crystal/frozen beta = 2.770 (kappa - 0.5926); scaling: kappa 2.00 to 3.68
```
Reading: the disordered region of Sigma(36x3) and Sigma(72x3) ends at beta 4.55 and 5.3, before scaling can set in (beta about 5.5). Sigma(216x3) reaches it only in a sliver near the end of the frozen phase; Sigma(360x3) has a closed wedge up to equivalent beta about 7; the three SU(2) groups have a wide region.
Lower end of scaling: chi(2,2) and chi(2,3) give the same equivalent coupling within .1 for kappa/c0 above about 3.4, not at 2.5.

## Freezing line (8^4 where available, else 6^4 or 4^4; 6^4 and 8^4 differ by .002 or less except near the end of the line)
- **2T** (kappa: beta): 11.25: 2.244, 5.625: 2.350, 5.6: 2.343, 3.4: 2.512, 3.375: 2.528, 2.7: 2.655, 2.25: 2.831, 2: 3.006, 1.8: 3.241, 1.7: 3.436, 1.6: 3.800
- **2O** (kappa: beta): 6.75: 3.406, 3.4: 3.689, 3.375: 3.724, 2.5: 3.980, 2: 4.345, 1.6: 5.350
- **2I** (kappa: beta): 8: 5.958, 4: 6.321, 3: 6.619, 2: 7.491, 1.5: 9.800
- **Σ(36×3)** (kappa: beta): 80: 2.615, 40: 2.670, 24: 2.747, 16: 2.853, 12: 2.969, 10: 3.070, 8.667: 3.172, 7.733: 3.273, 5.6: 3.710, 5: 3.957, 4.53: 4.258
- **Σ(72×3)** (kappa: beta): 53.33: 3.042, 26.67: 3.108, 16: 3.204, 10.67: 3.335, 8: 3.480, 6.667: 3.610, 5.778: 3.743, 5.156: 3.876, 4.8: 3.976, 4.36: 4.137, 3.73: 4.501, 3.5: 4.718, 3.3: 4.997
- **Σ(216×3)** (kappa: beta): 42.67: 3.774, 21.33: 3.865, 12.8: 3.997, 8.533: 4.180, 6.4: 4.389, 5.333: 4.581, 4.98: 4.670, 4.622: 4.782, 4.27: 4.918, 4.124: 4.987, 3.84: 5.141, 3.6: 5.292, 3.48: 5.480
- **Σ(360×3)** (kappa: beta): 40: 4.128, 20: 4.221, 12: 4.355, 8: 4.541, 6: 4.756, 5: 4.956, 4.5: 5.109, 4: 5.334, 3.75: 5.504, 3.5: 5.767, 3.35: 6.015, 3.25: 6.271
2T at kappa 1.6, 2O at 1.6 and 2.5, 2I at 1.5: middle of the hot/cold hysteresis on 6^4 (+-.1; 2I +-.4).

## Out of the disordered or flux-rich state into a perfect crystal (6^4; kappa: beta)
- **2T**: 0.253: 1.67, 0.319: 1.87, 0.394: 2.08, 0.488: 2.32, 0.637: 2.70, 0.788: 3.04, 0.919: 3.18, 1.01: 3.28, 1.12: 3.40, 1.31: 3.62, 1.45: 3.79
- **2O**: 0.152: 1.80, 0.191: 2.10, 0.236: 2.48, 0.293: 2.96, 0.383: 3.38, 0.473: 3.81, 0.551: 3.95, 0.608: 4.15, 0.675: 4.38, 0.787: 4.72, 1: 5.19, 1.2: 5.73, 1.3: 5.95, 1.4: 6.12
- **2I**: 0.0723: 2.34, 0.0911: 2.56, 0.113: 2.78, 0.139: 3.08, 0.182: 3.55, 0.225: 3.94, 0.263: 4.34, 0.289: 4.63, 0.321: 4.97, 0.375: 5.50, 0.5: 6.78, 0.65: 8.07, 0.8: 9.03, 1: 10.38
- **Σ(36×3)**: 1.8: 3.82, 2.27: 4.14, 2.8: 4.25, 3.47: 4.39, 3.9: 4.48, 4.2: 4.54
- **Σ(72×3)**: 1.2: 4.09, 1.51: 4.44, 1.87: 4.75, 2.31: 4.94, 3.02: 5.23
- **Σ(216×3)**: 0.96: 4.15, 1.21: 4.49, 1.49: 4.84, 1.85: 5.02, 2.42: 5.29, 2.99: 5.54
- **Σ(360×3)**: 0.8: 4.40, 1.01: 4.67, 1.24: 4.96, 1.54: 5.31, 2.01: 5.85, 2.49: 6.39, 2.9: 6.85
Sigma(360x3) on 8^4: same within .005 at kappa 1.54, 2.01, 2.9.

## Method
Raw outputs: stage25/outputs.tgz (unpack in the repository root).
F_dis: integral of dS/dbeta from beta = 0, hot starts, 6^4, 30 points (`heff_dis.py`). Freezing line: `heff_betac.py`. Crystals: slow cooling at fixed r = b1/b2 on 4^4 and 6^4, second cooling from the best state (`heff_ground.py`, `heff_refine.py`); F_crystal = 3 ln|H| + b1 a - b2 x, fluctuations checked on 4^4 (`heff_cry.py`): negligible near the lines except for the low-kappa ends. Crystals of a subgroup are included for the larger group (`heff_union.py`). Scaling: 12^4, chi(2,2) and chi(2,3) against plain SU(N) (`heff_beq.py`).

## Weak points
1. A better crystal than those found would move the crystal lines to smaller beta. Best states of 2O, 2I, Sigma(36x3) (and of Sigma(72x3), which uses it) still have defects; 2T, Sigma(216x3), Sigma(360x3) are perfect. All were grown on 4^4 (some 6^4), so patterns with other periods are not excluded.
2. End of the frozen phase: +-.05 to .1 in kappa except Sigma(360x3) (3.19). For 2T the freezing jump shrinks towards it (1.8 at kappa 11, .2-.4 at 1.6-1.7); a critical end point just before the crystal line is not excluded.
3. Past the jump, hot starts of 2O and 2I are partly glassy; the crystal line there is approximate, and whether the flux-rich state is a phase of its own needs larger volumes.
4. Half-and-half runs on 8^4 for Sigma(360x3) only bracket the line (melts below about 5.0-5.1, grows above 5.6-5.8 at kappa 1.54; 5.31 from free energy).
5. The crystal/frozen line in the figure joins the energy formula to the end point by a smooth curve.

## Update from stage 26 (12^4 and 16^4, stage26/flux.txt)
2O and 2I: the flux-rich state is confirmed at small kappa (2I .139; 2O .293, .473): sharp jump, hot and crystal starts agree just above it, no period-2 order. Probable at 2I .263, 2O .675 (crystal starts still melting). Open at 2I .375, .65 and 2O 1.0: both starts stay where they are.
2T: jump of about .35 in a at kappa 1.6 on 8^4 and 12^4 with hysteresis: first order at least down to 1.6. 
Better crystals (stage26 coolings): r* 2O 6.83, 2I 6.33, Sigma(36x3) 2.667; ends of the frozen phase 2O (1.47, 5.95), Sigma(36x3) (4.3, 4.5), Sigma(72x3) (3.17, 5.19). The figure and stage25/summary.txt include them; the tables above are older.

Coolings on 3^4 and 5^4 (240 runs, Sigma(36x3), 2O, 2I; `p26_cool35.jobs`): no state better than those on 4^4 at any r. Largest x/a on L = 3, 4, 5, 6: Sigma(36x3) 2.03, 2.667, 2.18, 2.35; 2O 6.29, 6.83, 6.44, 6.42; 2I 5.65, 6.33, 5.80, 5.77. The crystal lines and the figure stay as they are. The 5^4 and 6^4 coolings end in defective states, so they bound only what was found, not the true ground state.

2T end point, finished (216 runs, 8^4, 12^4, 16^4, 1500 + 8000 sweeps, hot and cold): the freezing jump stays first order down to kappa 1.6. Largest hot-cold difference of a on 8^4 / 12^4 / 16^4: kappa 1.6 .32/.34/.34, 1.65 .47/.47/.48, 1.7 .57/.59/.59, 1.8 .75/.76/.76. No volume dependence beyond 8^4. A straight line through these reaches zero near kappa 1.47, below the point where the crystal line takes over (1.55): no critical end point is seen before the crystal.
