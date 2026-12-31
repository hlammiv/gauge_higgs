# Stage 46: the four loose ends of the phase diagrams (plan, 2026-12-30; NOTHING STARTED, needs the user's approval)
The user wants all four closed for this paper. Costs are estimates scaled from earlier runs, to be replaced by timings of the pilots. Rules are written down before each production run.

**Second thoughts on A (12-30, after the user asked for its point): the fixed-orbit model is the exact limit r -> infinity of the potential model, and the mechanism is already shown for 2T, 2I and Sigma(360x3). Recommended instead: (i) descents, no lattice runs, showing for all seven groups a potential whose minimum is the H orbit; (ii) one kappa inside the scaling region with the existing code (2T, Sigma(360x3)). The full programme below only if wanted.**

## A, first half: DONE 12-30 (`scripts/vacuum_search.py`, stage46/vac_*.txt; no lattice runs)
Smaller test approved by the user (potentials for all groups; lattice check inside the scaling region only for 2T and Sigma(360x3)).
V0 = sum of the quartic channels that vanish at the H singlet: V0 >= 0 and V0 = 0 there, so the H orbit is a global minimum by construction, for every positive choice of these couplings. Descents from random fields test that nothing else has V0 = 0:
| H | field | channels in V0 (Casimir) | descents ending on the H orbit |
|---|---|---|---|
| 2T | spin 3 | J = 2 | 300/300 |
| 2O | spin 4 | J = 2 | 300/300 |
| 2I | spin 6 | J = 2, 4, 8 | 300/300 |
| Sigma(36x3) | (2,2) | 3, 8 | 300/300 |
| Sigma(72x3) | (4,1) | 3, 6, 8, 12, 20 | 300/300 |
| Sigma(216x3) | (3,3) | 3, 8, 12, 18, 20, 27 | 60/60 |
| Sigma(360x3) | (6,0) | 3, 8, 15 | 300/300 |
No local minimum elsewhere was met. Orbit test: all quartic channels and the gauge masses. phi and -phi, or the U(1) phase, are not distinguished. Numerical, not a proof of uniqueness.

## A, second half: lattice check inside the scaling region (rules written 12-30 before any run; `p51_desk.jobs`, 96 runs, stage46/v_*)
|phi| = 1, potential strength r kappa; r = infinity is the locked model. 2T: kappa = 4 (line at beta 2.4806), 8^4, r = 25 50 100 250 1000. Sigma(360x3): kappa = 3.5 (line at 8.536), 6^4, r = 100 200 500 1000 3000 (cubic term .2).
1. Scaling point (2T beta = 2.4, Sigma(360x3) beta = 6.0): plaquette against r, divided by dP/dbeta of the locked model (runs at beta +-.05, +-.1) = shift of the gauge coupling dbeta(r). Hot and cold starts must agree.
2. Freezing line: shift = -(1/DeltaE) int_r^inf kappa (<V>_ord - <V>_dis) dr' at the locked beta_c (stage 8). Uses only pairs whose hot and cold plaquettes stay apart; if they do not, half-and-half starts as in B.
Pass: both shifts go to zero like 1/r (line in 1/r through the locked value, chi2/dof < 2) and at the largest r are within 2 sigma of zero or below .5 % of beta. Then the potential only shifts the coupling and the scaling region is the same.
Fail: a jump in r at fixed beta, or a limit other than the locked model.
Weak r (sites far from the H orbit) is expected to deviate; reported, not counted as failure.
Measured speeds: 2T 13 ms/sweep on 6^4, Sigma(360x3) 120 ms: about 9 core h.

## A. Real Higgs potential instead of a fixed orbit: 2O, Sigma(36x3), Sigma(72x3), Sigma(216x3) (rest: Sigma(360x3) at small kappa)
Have: 2T (`orbit_pot.cpp`), 2I (`orbit_pot6.cpp`), Sigma(360x3) (`orbit_pot_su3.cpp`). Missing: fields 2O spin 4 (9 real components), 36x3 (2,2) (27 real), 72x3 (4,1) (35 complex), 216x3 (3,3) (64 real).
1. Potential. All quartic channels; the H singlet is the global minimum for part of the couplings f >= 0. Choose couplings deep in the good region: scan, at least 300 descents from random fields must all end on the H orbit.
   phi and -phi (real fields), or the U(1) phase (4,1), give extra equal vacua: the reason for the 2I domain trouble and for the cubic term of Sigma(360x3). Add the cubic invariant that SU(N) allows for these fields; check with descents that the vacuum stays.
2. Code: one program for all four, D(U) on the field, potential as a sparse polynomial, checked against the group tables. Tests as before: action identities, r -> infinity = locked model, jumps on/off, SU(N) at kappa = 0.
3. Runs: shift beta_c(r) - beta_c(locked) = -(1/DeltaE) int kappa (<V>_ord - <V>_dis) dr (stage 8), 6^4 with a check on 8^4, kappa = 12, 20, 40; r kappa from 30 kappa to 1000 kappa, hot and cold. r range fixed from a pilot (lesson of 2I: too weak a potential fails the straight line in 1/r).
4. New: one kappa INSIDE the scaling region (kappa about 2.5-4 for the SU(3) groups, 6 for 2T), for all seven groups: loops and freezing line with the potential against the locked model. The earlier tests only cover kappa >= 8, where the SU(3) groups have no scaling region.
5. Wrong-shape starts, 16 per group.
Reference cost: Sigma(360x3) 52 runs, 5.5 core h planned (28 complex components). Estimate 100-250 core h for all, mostly 216x3.
Not covered: |phi| = 1 stays fixed. A free radius would be a further step (one group as a check, e.g. 2T): DECISION.

## B. Low-kappa end of the SU(2) lines (12-30: method changed before the production runs)
Now: midpoints of fast hot/cold ramps, 2T 4 points (beta 5-12), 2O 4 (beta 8-24), 2I 7 (beta 7-24).
**Why not free energies:** at low kappa the transition is weakly metastable. At kappa = .8, 8^4, starts from the wrong phase change over within a few hundred sweeps, so the two branches do not stay in their phases, which the free-energy method requires.
**Method (`scripts/half_bisect.py`, program `src/orbit_mixed.cpp` with OM_START=gslab):** L^3 x 2L, one half disordered (random gauge transform of U = 1: no trapped flux), other half U = 1. The favoured phase fills the box; bisection in kappa at fixed beta to a width of .002.
Rules, fixed before the production runs:
- beta: 2T 3.944 5 6 8 12 20 40 100; 2O 6.8535 8 10 14 24 50 100; 2I 6.926 7.5 8.5 10 14 24 50 100. The first of each group is a test against an existing free-energy or mixed-phase point (kappa = 1.5, 1.25, 3).
- 8^3x16: 4 independent bisections per beta; 12^3x24: 2. Value = mean, error = scatter/sqrt(n) and half the final width (.001) in quadrature. Points used in the figure: 12^3x24; the difference to 8^3x16 is quoted as size effect.
- A first test that disagrees with the older point by more than 3 combined errors stops the use of the method until understood.
- Check at the other end: kappa_c(beta) against 1/beta must reach the spin-model ends .5065(10), .5125(25), .5485(10).
Estimate: about 40 core h.

Queued 12-30 (`p50_desk.jobs`, `p50_loranne.jobs`, output stage46/): after the 2T glueball runs; 12^3x24 runs take their centre from the four 8^3x16 results. Final driver: scan, then the jump is halved 3 times; site rotations on.
**Extra scaling-onset points (user approved):** Wilson loops at beta = 5.5, 5.6 (both sides of 5.55), 12^4, two seeds: Sigma(360x3) kappa 3, 4, 5.2; Sigma(72x3) 3.5, 3.7; Sigma(36x3) 3.2; Sigma(216x3) 4.5 (28 runs in p50_desk.jobs).

12-30, 10:35 pm: order changed, since the 2T glueball runs are slower on the desktop than estimated (6.5 h of CPU per 18^4 run): `p53_desk.jobs` = p50_desk + p50_loranne + p51 (262 runs) starts when 8 of the 14 running chains are done; the 56 glueball runs not yet started follow (`stage46/queue_desk.sh`).

## C0. Where scaling starts: peak of the plaquette derivative (12-30, user's choice; replaces 2.2 / 5.7 in C)
| | peak | source | T_c/sqrt(sigma) there | a sqrt(sigma) |
|---|---|---|---|---|
| SU(2) | 2.23(2), same on all lattices from 8^4 | Engels, Scheideler hep-lat/9610019 (C_V = beta^2 dP/dbeta) | .665(5) (+-.008 with the error of the peak), 94 % | .448(4) (+-.025) |
| SU(3) | 5.55(2) | OURS: su3curve/, 6^4 and 8^4, step .05, polynomial fits of degree 7-9 (dP/dbeta 5.50-5.56, beta^2 dP/dbeta 5.54-5.58); no published number found | .594(13), 92 % | .561(6) |
SU(3): 5.55(1) is also the deconfinement coupling at T = 3 (table in arXiv:1105.5284), a sqrt(sigma) from hep-lat/9711003 (.5727(52) at 5.54, .5064(28) at 5.6; the authors call 5.54 affected by lattice artefacts). SU(2): interpolation of hep-lat/0307017.
At the peak both theories are 6-8 % below the continuum T_c/sqrt(sigma): the same criterion for both groups, unlike 2.2 (8 %) and 5.7 (2.5 %). The peak is the MIDDLE of the crossover, so it is a lower bound of the scaling region, not a statement of small lattice errors.
Consequences: SU(3) groups lose scaling at kappa = 3.3, 3.8, 4.6, 5.3 (36, 72, 216, 360 x 3; was 3.2, 3.7, 4.5, 5.1 with 5.7). 2T: line at b = 2.25 for kappa = infinity against 2.23(2): undecided within the error.
To do: plain SU(3) (and SU(2) as a check) dP/dbeta on 12^4 with the susceptibility, and the same peak for 2T + Higgs at several kappa.

## C. Where scaling starts, measured
**User's criterion (12-30): the threshold is the value of T_c/sqrt(sigma) that the plain theory (kappa = 0) has at beta = 2.2 (SU(2)) and 5.7 (SU(3)).** From the published plain values (hep-lat/0307017, tables of a sqrt(sigma) and T_c/sqrt(sigma)):
| | beta | T_c/sqrt(sigma) | of the continuum value | a sqrt(sigma) |
|---|---|---|---|---|
| SU(2), interpolated between T = 3 (2.1768: .6474(111)) and T = 4 (2.2986: .6818(35)) | 2.2 | **.654(9)** | 92 % of .7091 | .485(7) |
| SU(3), T = 4 is at 5.6924 (.6296(30)) | 5.7 | **.630(3)** | 97.5 % of .6462 | .393(2) |
(three interpolations for SU(2): .652 to .656.) Plain T = 2, 3 for SU(2) are published, so no plain runs are needed.
The ratio changes slowly with beta (SU(3): .003 is about .04 in beta), a sqrt(sigma) fast (1 % is about .005 in beta). So: LOCATE the start by a sqrt(sigma) = .485 / .393, then CHECK that T_c/sqrt(sigma) there equals the threshold.
Consequence with the loops already measured (b = equivalent plain coupling at the freezing line): 2T has b = 2.25 at kappa = infinity, above 2.2, so scaling would never be lost; SU(3) groups lose it where b = 5.7: kappa about 3.2, 3.7, 4.5, 5.05 (36, 72, 216, 360 x 3).
Runs: (1) 2T + Higgs, kappa = 6, 12, 40, infinity: a sqrt(sigma) and T_c at T = 3, 4 near the threshold; (2) one point per SU(3) group near b = 5.7 at the edge of the frozen phase; (3) 2O, 2I one point.
Code: loop measurements of `loopact` (OC_BR, t = 0) are those of the nearest group element; add the same for the full link U. Estimate 50-150 core h.

## D. Leading-order action of 2O and 2I: the flux-crystal boundary
Now: best crystals have defects; hot starts partly glassy; open at 2I kappa .375, .65 and 2O 1.0.
1. Replica-exchange search for a better crystal on 4^4 and 6^4 (240 plain coolings found nothing better), 2. half crystal / half disordered starts on 8^4 and 12^4 at about 5 kappa per group: gives the boundary without knowing the crystal's entropy.
Stop rule: if the search finds nothing better, the line is quoted with the half/half interval as its error. It is an artefact of the truncated action, so no further effort. Estimate 200-300 core h.

## Order and computers
B can start first (code exists), then C1, D2; A needs code first and is the most important. Total estimate 450-900 core h, 5 % or less of the glueball campaign (18000). lenore, desktop and loranne after their present queues; LQ stays with the campaign.

## Result of the potential check inside the scaling region (12-31; stage46/v_*, 96 runs, scripts/pot_check.py -> stage46/pot_check.txt)
| | 2T, kappa = 4 | Sigma(360x3), kappa = 3.5 |
|---|---|---|
| scaling point, shift of beta | -.118(9)/r, chi2 .6/4; -.0048(4) at r = 25, -.0002(4) at r = 1000 | -.002 to -.003, error .0013, for all r >= 500 (.05 %); line in 1/r chi2 10.0/4 |
| freezing line, shift of beta | +.375(34)/r, chi2 3.1/4; +.61 % at r = 25, +.02 % at r = 1000 | +187(8)/r, chi2 2.1/2; +4.4, +2.2, +.73 % at r = 500, 1000, 3000 |
| rules | passed | two formal misses |

Formal misses of Sigma(360x3): (1) line: +.73 % at the largest r (limit .5 %); it follows 1/r, so .5 % is reached at r about 4400, which was not run. (2) scaling point: chi2/dof 2.5 (limit 2), because the shift stays at -.003(1) instead of falling; it is .05 % of beta, and all points share the one locked value.
r = 100 and 200 are too weak for Sigma(360x3) at beta = 8.536: both starts end in the same disordered phase (only .7 % and 60 % of the sites near the orbit), so the frozen phase is not stable there at this beta. No additional transition was seen in any run.
One 2T run (r = 1000, beta = 2.4, cold, seed 1) melted late and is excluded (plaquette error > .003).

## Result of the low-kappa lines (12-31; all 138 runs, scripts/lowk_lines.py -> stage46/lowk_lines.txt)
23 points on 8^3 x 16 (4 seeds) and 12^3 x 24 (2 seeds); errors .1-.2 % of kappa. The figure uses 12^3 x 24.
- Volume: large minus small, chi2 41/23 (p about .01). Not pure noise: 2O at beta >= 14 and 2I at beta >= 50 are higher on the large lattice by .2-.5 %, largest at 2I, beta = 100: +.0047(15) (.75 %, 3.1 sigma). Invisible in the figure.
- Tests against older points: 2T 1.4951(9) against 1.500, 2I 3.0000(31) against 3.0, 2O 1.2586(6) against 1.25 at beta 6.86(2): 2-3 sigma, .7 % in kappa (.7 % in beta), below the limit of 3 sigma.
- All lines run into the beta = infinity ends like 1/beta.

### Correction (12-31, written before the new runs)
The potential of Sigma(360x3) is V + .2 (1 - Re I3) (stage 8), both multiplied by r kappa. orbit_pot_su3 printed only V, and pot_check.py used V alone for the shift of the freezing line: the Sigma(360x3) line numbers in the table above (+4.4, +2.2, +.73 %) are NOT valid. The runs themselves and all plaquettes are right; 2T has one term and is not affected.
New runs (stage46/w_*, program prints the full potential with 9 digits): line at beta = 8.536, r = 500, 1000, 3000, 6000, hot and cold, 2 seeds, 7500 sweeps; scaling point beta = 6.0: r = 3000, 6000 and the locked model with 3 more seeds, hot and cold. Rules unchanged: 1/r with chi2/dof < 2; at the largest r within 2 sigma of zero or below .5 % of beta.
Stage 8 (kappa >= 8) used the same V alone: control at kappa = 12 with the full potential, r and beta as in stage 8.

### Corrected result, Sigma(360x3) (12-31, scripts/pot_check2.py -> stage46/pot_check2.txt)
| | shift of beta |
|---|---|
| line, kappa = 3.5 | +5.6, +2.8, +.94, +.47(1) % at r = 500, 1000, 3000, 6000; r^2 dPot constant, chi2 1.3/3 |
| line, kappa = 12 | +1.05, +.53, +.26 % at r = 50, 100, 200; chi2 .1/2 |
| scaling point, kappa = 3.5 | -.03 to -.05 %; r = 6000: -.0015(12); line in 1/r chi2 11.2/5 with the old single pair of locked runs |

Line: PASSED (1/r, and .47 % < .5 % at the largest r). Scaling point: the size passes, chi2/dof 2.2 is still above 2. Open: 6 more locked runs (w_*_lock_*), which wait behind the 2T glueball runs.

Scaling point, final (12-31; 6 more locked runs, reference P .59515(5), n = 8; the old pair .59536 was high by 2 sigma): shifts of beta between -.0013 and +.0007, errors .0008-.0021; r = 6000: +.0004(10); line in 1/r chi2 5.3/5. PASSED. With this the potential check inside the scaling region is passed for 2T and Sigma(360x3), line and scaling point.
