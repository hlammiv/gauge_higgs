# Stage 11: 2I with a real potential instead of a locked Higgs (rules written 2026-12-22, 10:20 pm, before the runs)
f2 = f4 = r kappa (stage6_rules.md, rule 6), `src/orbit_pot6.cpp`, 8^3x16. kappa = 8, 20, 40; r = 3, 10, 30; e0 = .064 .078 .091 .105 (inner values of the Stage 6 grid). 36 jobs.
Plus 6 wrong-orbit starts (|6,6>+, order 24) at kappa = 8, 40, e0 = .078. Timing 0.2 s/sweep, 13000 sweeps: 43 min per job, **about 30 core-hours**.
1. Delta(kappa, r) = mean over e0 of b_pot(e0) - b_locked(e0), same lattice and e0 (Stage 6 runs).
2. Linear fit in 1/r at each kappa; pass = Delta(r -> infinity) within 2 sigma of zero at all three (one miss below 3 sigma is reported, not hidden). chi2/dof > 3: drop r = 3.
3. Wrong start: b, <V2+V4> and W must agree with the normal start within 3 sigma; otherwise that r does not select 2I in practice.
4. One volume only. 12^3x24 would cost about 5 times more and is not planned unless rule 2 fails.
