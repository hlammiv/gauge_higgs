# Stage 46: the four loose ends of the phase diagrams (plan, 2026-12-30; NOTHING STARTED, needs the user's approval)
The user wants all four closed for this paper. Costs are estimates scaled from earlier runs, to be replaced by timings of the pilots. Rules are written down before each production run.

## A. Real Higgs potential instead of a fixed orbit: 2O, Sigma(36x3), Sigma(72x3), Sigma(216x3) (rest: Sigma(360x3) at small kappa)
Have: 2T (`orbit_pot.cpp`), 2I (`orbit_pot6.cpp`), Sigma(360x3) (`orbit_pot_su3.cpp`). Missing: fields 2O spin 4 (9 real components), 36x3 (2,2) (27 real), 72x3 (4,1) (35 complex), 216x3 (3,3) (64 real).
1. Potential. Quartic channels of our symmetry paper; there the H singlet is the global minimum for part of the couplings f >= 0. Choose couplings deep in the good region: scan, at least 300 descents from random fields must all end on the H orbit.
   phi and -phi (real fields), or the U(1) phase (4,1), give extra equal vacua: the reason for the 2I domain trouble and for the cubic term of Sigma(360x3). Add the cubic invariant that SU(N) allows for these fields; check with descents that the vacuum stays.
2. Code: one program for all four, D(U) on the field, potential as a sparse polynomial, checked against the group tables. Tests as before: action identities, r -> infinity = locked model, jumps on/off, SU(N) at kappa = 0.
3. Runs: shift beta_c(r) - beta_c(locked) = -(1/DeltaE) int kappa (<V>_ord - <V>_dis) dr (stage 8), 6^4 with a check on 8^4, kappa = 12, 20, 40; r kappa from 30 kappa to 1000 kappa, hot and cold. r range fixed from a pilot (lesson of 2I: too weak a potential fails the straight line in 1/r).
4. New: one kappa INSIDE the scaling region (kappa about 2.5-4 for the SU(3) groups, 6 for 2T), for all seven groups: loops and freezing line with the potential against the locked model. The earlier tests only cover kappa >= 8, where the SU(3) groups have no scaling region.
5. Wrong-shape starts, 16 per group.
Reference cost: Sigma(360x3) 52 runs, 5.5 core h planned (28 complex components). Estimate 100-250 core h for all, mostly 216x3.
Not covered: |phi| = 1 stays fixed. A free radius would be a further step (one group as a check, e.g. 2T): DECISION.

## B. Low-kappa end of the SU(2) lines
Now: midpoints of hot/cold intervals, 2T 4 points (beta 5-12), 2O 4 (beta 8-24), 2I 7 (beta 7-24). Replace by free energies (`ti_betac.py`, dense beta integral as in stage 18-20), 6^4 and 8^4, OM_START=gauge above beta about 18.
kappa: 2T .6 .7 .8 .9 1 1.25; 2O .65 .75 .85 1; 2I .7 .8 .9 1 1.25 1.5 2 2.5 (kappa = 2 had no plateau with the mixed-phase method).
Check: 1/beta_c against kappa must reach the spin-model ends .5065(10), .5125(25), .5485(10), as for SU(3).
Estimate 60-120 core h. No new code expected.

## C. Where scaling starts, measured
Criterion: T_c/sqrt(sigma) within a tolerance of its continuum value, SU(2) .7091(36), SU(3) .6462(30). Published plain values at T = 4: .6818 (-4 %), .6296 (-3 %).
The start depends on the quantity: the SU(3) 0++ mass is still about 19 % low at a sqrt(sigma) = .31. So quote T_c/sqrt(sigma) and show 0++. Tolerance (5 % proposed): DECISION, fixed before the runs.
1. Plain SU(2), SU(3) at T = 2, 3 (T >= 4 published): transition and sqrt(sigma) there.
2. 2T + Higgs, kappa = 6, 8, 12, 20, 40, infinity: deconfinement at T = 3, 4 and sqrt(sigma) below the freezing line. This decides whether scaling is lost at a finite kappa. The equivalent coupling at the line is 2.41, 2.30, 2.25 for kappa = 8, 20, infinity; T = 4 needs 2.30.
3. SU(3) groups: loops already show b = beta within .042, so the plain SU(3) result carries over; one check point per group at small kappa.
Code: loop measurements of `loopact` (OC_BR, t = 0) are those of the nearest group element; add the same for the full link U. Estimate 100-200 core h.

## D. Leading-order action of 2O and 2I: the flux-crystal boundary
Now: best crystals have defects; hot starts partly glassy; open at 2I kappa .375, .65 and 2O 1.0.
1. Replica-exchange search for a better crystal on 4^4 and 6^4 (240 plain coolings found nothing better), 2. half crystal / half disordered starts on 8^4 and 12^4 at about 5 kappa per group: gives the boundary without knowing the crystal's entropy.
Stop rule: if the search finds nothing better, the line is quoted with the half/half interval as its error. It is an artefact of the truncated action, so no further effort. Estimate 200-300 core h.

## Order and computers
B can start first (code exists), then C1, D2; A needs code first and is the most important. Total estimate 450-900 core h, 5 % or less of the glueball campaign (18000). lenore, desktop and loranne after their present queues; LQ stays with the campaign.
