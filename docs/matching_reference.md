# Matching campaign: reference (conventions, final numbers, where everything is)
Written 2026-12-23. This is the entry point. Stage documents hold the details and the rules fixed before each run; where they differ from this page, this page is newer.
Tables are regenerated from raw output by `python3 scripts/collect_results.py` -> `results/betac_all.csv` (every beta_c(kappa), lattice, method, source) and `results/betac_infinity.csv`.

## 1. Model and conventions
- Orbit-locked model in unitary gauge, links only: **S = beta sum_p (1 - Re Tr U_p / N) - 2 kappa sum_links W(U)**, W(U) = Re <phi_0| D(U) |phi_0>, |phi_0| = 1, phi_0 the H-singlet of the Higgs irrep. W(1) = 1 and W(hU) = W(U) for h in H, so kappa -> infinity is the H Wilson theory at the same beta. 4 dimensions, periodic.
- This differs from docs/conventions.md (older HMC code: radial mode, lambda), but beta and kappa have the same normalisation at |phi| = 1.
- Code: `src/orbit/orbit_su2.hpp`, `orbit_su3.hpp` (model); `src/orbit_mixed.cpp`, `orbit_mixed_su3.cpp` (simulation); `src/orbit_pot*.cpp` (potential instead of locking); `src/orbit_spin*.cpp` (beta = infinity); `src/su2_loops.cpp`, `su3_loops.cpp` (Wilson loops). Build: `scripts/build_su3.sh` and the comments at the top of each file.

| H | code name | order | Higgs irrep | quadratic Casimir |
|---|---|---|---|---|
| 2T | 2T | 24 | spin 3 | 12 |
| 2O | 2O | 48 | spin 4 | 20 |
| 2I | 2I | 120 | spin 6 | 42 |
| Sigma(36x3) | S108 | 108 | (2,2), dim 27 | 8 |
| Sigma(72x3) | S216 | 216 | (4,1), dim 35 | 12 |
| Sigma(216x3) | S648 | 648 | (3,3), dim 64 | 15 |
| Sigma(360x3) = Sigma(1080) | S1080 | 1080 | (6,0), dim 28 | 18 |

## 2. Methods
**Free-energy locator** (`scripts/ti_betac.py`; pure group `ti_pure.py`). a = <sum_p (1 - Re Tr U_p/N)>/V. Disordered phase integrated up from beta = 0, ordered phase down from its exact beta = kappa = infinity value:
  int_0^bc a_dis + int_bc^beta0 a_ord = 3 ln|H| + K,  K = int_kappa^inf 8 (<W>_beta0 - w1) dkappa',  w1 = one-link value at beta = 0.
  In practice beta_c = beta* + (3 ln|H| + K - I)/Delta E, Delta E the jump of a; where |beta_c - beta*| > .02 the jump is measured between the two and integrated. No pure-H run enters the Higgs side.
- K for kappa >= 8: Gaussian part exact, remainder one polynomial in 1/kappa' per lattice. For small kappa: spline through dense nodes. The single-unit beta_c printed by ti_betac.py is NOT the result at small kappa.
- beta_c > 6 in SU(3): the beta integral must resolve the crossover near 5.6: `scripts/beta_integral.py` with the plain SU(3) curves in su3curve/.
- SU(3), beta > 8: disordered phase is started from a random gauge transform of U = 1 (OM_START=gauge); random starts trap flux above beta ~ 18.
**Mixed-phase locator** (stages 2, 3, 6, 16): slab in the ensemble with fixed plaquette action; plateau in e0. Used for U(1), 2T, 2I, and as a cross-check for 2O. It has no plateau for Sigma(1080).
**Multicanonical / flat histogram:** 2T (stage 4/5), Sigma(1080) on 2^4 (stage 17).
**Vacuum counting:** on L^4 the frozen phase has weight D = |Hom(Z^4,H)|/|H| (2T 244, 2I 636, Sigma(1080) 3258). beta_eq(L) = beta_c - ln D/(L^4 Delta E). Our free-energy beta_c leaves ln D out (bulk value); multicanonical runs put it in as the phase weight.
**Extrapolation:** quartic in 1/kappa, kappa = 8-160, 8^4; error = fit (+) |quartic - cubic| (+) mean 8^4 - 6^4 shift. 2I: cubic, kappa = 4-80, 12^3x24, error with |cubic - quadratic|.
**Statistics:** errors of time averages include the measured autocorrelation (tau is printed in each output line).

## 3. Match at kappa -> infinity
| H | Higgs, kappa -> infinity | pure group | difference | Higgs error: fit / order / volume | blind value committed before pure runs |
|---|---|---|---|---|---|
| 2T | 2.15496(21) | 2.15468(5) (8^4, new seeds, pure2T_fe/; first run 2.15463(15), raw output not kept); 2.15471(10) (16^3x32) | 1.3 / 1.1 sigma | .00019 / .00008 / .00005 | first value 2.1545(28): 877b616; the sharper one is not blind |
| 2O | 3.1862(27) | 3.18583(27) | .1 | .0007 / .0004 / .0026 | ca3192a |
| 2I | 5.6599(69) | 5.66143(38) (12^3x24) | .2 | .0008 / .0068 / .0011 | 421ff04 (a 600-sweep timing run had been seen) |
| Sigma(36x3) | 2.5625(13) | 2.56230(2) | .1 | .0003 / .0013 / .0000 | 7f02ab5 |
| Sigma(72x3) | 2.9780(12) | 2.97771(2) | .3 | .0001 / .0012 / .0001 | 040fc5d |
| Sigma(216x3) | 3.6887(11) | 3.68879(3) | .05 | .0002 / .0011 / .0001 | 4fde0ff |
| Sigma(360x3) | 4.0418(21) | 4.04128(3) | .2 | .0002 / .0021 / .0002 | cbc5045 (first blind value 4.0375(134): 6ed9f23) |

Pure values on 8^4 unless noted; 6^4 values in results/betac_infinity.csv. Pure errors are statistical only.
Independent checks of the locator: pure 2T, three methods within .0002; 2O at three kappa within .0011 (stage 16); 2T and 2I at finite kappa (stage 7 rules); Sigma(1080) on 2^4: flat histogram 3.92778(46), free energy 3.9278(1) (stage 17).
Loops: 2T, 23 of 24 Wilson loops at matched coupling within 2 sigma (stage 4/5).
Published pure-group values: `docs/published_freezing_couplings.md` (all within 7 %; the 3.935(5) of Sigma(1080) is a 2^4 value and agrees with ours there).

**Potential instead of locking:** 2T passes, r >= 3 (stage 4/5). Sigma(1080) passes at kappa = 20, 40; shift at kappa = 12 (stage 8). 2I: the rule fixed beforehand (r = 3-30) failed; with r = 100, 300 added the shift goes to zero for r >= 30, a range chosen after seeing the data (stage 11). Not done for 2O and the other three SU(3) groups.

## 4. Freezing line at finite kappa and its ends
All points: results/betac_all.csv. Quote 8^4 (free energy) or 12^3x24 (mixed phase). Not usable: 2I, kappa = 2 (no plateau; chi2/dof 1900).
One first-order line runs from (beta_c(H), kappa = infinity) to (beta = infinity, kappa_c):

| H | kappa_c at beta = infinity (spin model) | from the line itself | smallest kappa measured | scaling region below the line disappears at kappa |
|---|---|---|---|---|
| 2T | .5065(10) | | 1.5 (ramps below) | about 20 (depends on the convention) |
| 2O | .5125(25) | | 1.25 (ramps to .675) | never |
| 2I | .5485(10) | | 3 (ramps below) | never |
| Sigma(36x3) | 1.48(2) | 1.497(8) +- .014 | 1.6 | 3.0-3.2 |
| Sigma(72x3) | 1.625(25) | 1.621(11) +- .014 | 1.8 | 3.5-3.7 |
| Sigma(216x3) | 1.58(2) | 1.577(12) +- .014 | 1.8 | 4.2-4.5 |
| Sigma(360x3) | 1.64(2) | 1.638(11) +- .014 | 1.8 | 4.8-5.05 (stage 13; before the line was measured: 4.7-5.1) |

"From the line": 1/beta_c quadratic in kappa for kappa <= 2.5; second error = change with the fit form (stage 20). At kappa <= 2.5 the 6^4 and 8^4 lines agree (chi2 3.5 for 10 points, stage 21). Spin-model errors are interval half-widths, not a finite-size analysis.
**Scaling: what is measured and what is assumed.** Measured: the equivalent plain SU(N) coupling b at (beta, kappa), from chi(2,2) on 12^4 with other loops as checks (stage 9, 16, 18). Assumed, not measured here: plain SU(N) starts to scale at 2.2-2.3 (SU(2)), 5.7-6.0 (SU(3)), the usual crossover ranges.
The onset is a smooth crossover, so its position depends on the scaling violation one accepts. No effect for 2O and 2I (b at the line far above 2.3); .2-.3 in kappa for the SU(3) groups; decisive for 2T (b at the line 2.41, 2.30, 2.25 at kappa = 8, 20, infinity: lost near 20 with 2.3, never with 2.2).
A tolerance on a physical ratio (e.g. T_c/sqrt(sigma)) would replace the assumption; the user decided on 2026-12-23 to leave it as it is.

## 5. Figures and scripts
| Item | Script (arguments) | Raw data |
|---|---|---|
| phase_diagram_scaling.png | `phase_figure2.py` (some points typed in: lists S, O, NEAR, RO; same values as the csv) | all below |
| stage3_matching.png | `stage3_figure.py` | stage3a, 3a_lor, 3b, 3c, 3c_len |
| 2T, kappa >= 8; <= 3 | `global_analyze.py 2T stage10 s10 6`; `stage10_low.py` | stage10, stage10g |
| 2T pure, second locator, potential, loops | `stage4_analyze.py`, `stage5_analyze.py`, `muca_analyze.py` | stage45, _len, _lor, _muca |
| 2O, kappa >= 8; <= 6; pure | `global_analyze.py 2O stage12 s12 8.8`; `stage16_line.py`; `ti_pure.py` | stage12, stage16, pure2O |
| 2I; pure; potential | `stage6_analyze.py stage6 stage6_len stage6_lor`; same with pure2I; `stage11_analyze.py` | stage6*, pure2I, stage11 |
| Sigma(1080): first, second blind value; pure; potential | `stage7_analyze.py`; `stage7b_analyze.py`; `ti_pure.py`; `stage8_analyze.py` | stage7, stage7b, pure1080, stage8 |
| Sigma(1080), kappa 2-4.5 | `stage13_analyze.py`, corrected in stage 18 and 20 | stage13, 13g, 13g_lor |
| Sigma(1080) on 2^4 | `h_muca_select.py`, `h_muca_analyze.py` | stage17 |
| Other SU(3) groups: kappa >= 8, pure | `global_analyze.py S108|S216|S648 stage15 <same> 6|6.5|8` | stage15 |
| ... kappa 2-6 (6^4; LL=8 for 8^4) | `stage18_analyze.py` | stage18, 18n; stage19, 19n |
| ... kappa <= 2.5, beta0 = 100; ends | `stage20_analyze.py` (LL=6 for 6^4), `stage20_ends.py` | stage20, 20n, 20r, su3curve; stage21 |
| Wilson loops | `stage9_analyze.py stage9 stage9_len stage9_lor stage9b stage16 stage18` | same |
| Ramps, Polyakov loops, spin model | `phase_analyze.py` | phase1080, phased*, phase2I*, phase2Ib*, spin_slab |
| U(1) calibration | `stage2_analyze.py`, `muca_analyze.py` | stage2, 2b, 2c, 2m* |

Output lines carry group, lattice, kappa, beta (or e0), errors, tau. They do NOT all carry seed, sweeps and start; those are in the job lists (*.jobs) and stage scripts. The code version is the commit of the stage. h_muca_su3 does not print its b0: the files t_S1080_L2_s1-3 were run at 4.0, all later ones at 3.93.

## 6. Corrections made on the way (do not reuse the old numbers)
1. Sigma(1080) at kappa <= 4 and the other groups at kappa = 2: integration through the SU(3) crossover (stage 18).
2. Sigma(1080) kappa = 2: 33.8 -> 33.0 (wrong) -> 33.97(34). Trapped flux in hot starts (stage 20).
3. Sigma(1080), 2^4 flat histogram 3.931(1) -> 3.92778(46) (more statistics; stage 17).
4. 2T beta = infinity end is first order, not continuous (phase_diagram_result.md).
5. 2O kappa = 2: one branch had left its phase at beta* = 4.85; rerun at 4.75.
6. Everything about SU(2) -> 2T before 2026-12-22 (beta_c 1.0-2.27) was on the wrong orbit (stage 0) and is not part of this campaign.

## 7. What the results do not show
- Match errors for the SU(3) groups and 2I are dominated by the order of the 1/kappa series, a cautious allowance: agreement at .05-.3 sigma is expected, not a sign of overestimated precision elsewhere.
- Both sides of each match use the same locator, so a common bias would cancel. The independent checks in section 3 cover 2T, 2I, 2O and Sigma(1080), not the other three SU(3) groups.
- 2O still drifts by -.002 to -.003 from 6^4 to 8^4; 3.1858 is an 8^4 value, not the infinite-volume one.
- U(1) calibration missed its own rule for q = 3 (3.8 sigma, .03 %); accepted by the user (stage 2).
- Confinement of 2I between beta 2.2 and 5.7 was not tested with Polyakov loops.
- Sigma(168)xZ3 and Sigma(60)xZ3 were stopped on request; partial stage15 output exists only on disk and is not analysed.
