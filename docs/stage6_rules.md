# Stage 6 rules: SU(2) + spin-6 Higgs -> 2I (2026-12-22, written before any production run)

Seen before writing this:
- code timing tests at L=4, including kappa=8, 40 hot/cold ramps with beta step 1 (300-sweep ramps): the branches split between beta = 5 and 7;
- **a slip:** one 600-sweep pure-2I timing run (4^3x8, e0=0.05) printed b = 5.52. Pure-H runs were meant to wait until after unblinding. The number is not used
  for any choice below, and pure 2I does not run again until the blind value is committed. Published values: 5.82(8), 5.85(5).
- L=4 multicanonical tests at kappa=8 and 40.

1. Map (32 jobs): kappa = 2 ... 40, beta = 1 ... 9 step 0.5, hot and cold, L = 6, 8. First-order kappas = those where the hot and cold branches differ.
2. e0 grid, from the map only: with e_o, e_d the ordered and disordered values of 1-plaquette just outside the two-branch interval at kappa = 8,
   seven equally spaced values from e_o + 0.15 (e_d-e_o) to e_o + 0.85 (e_d-e_o). The same grid for every kappa.
3. Scan: all first-order kappas from the map list plus 80; 8^3x16 and 12^3x24. Plateau rule and extrapolation as Stage 3: cubic in 1/kappa, all kappa, 12^3x24;
   error = fit (+) |cubic-quadratic| (+) L shift. Committed before any pure-2I run.
4. Pure 2I with the same locator, grid and lattices. Match = within 2 sigma, whatever the published value.
5. Second locator: su2_muca GRP=2I, weight 636 (scripts/hom_count.py), used only with at least 10 crossings per seed.
6. Potential: f2 = f4 = r kappa (V2 = V4 = 0 on the 2I orbit; F > 0, G > -7.54 F, so 2I is the global minimum by the paper's j=6 analysis), src/orbit_pot6.cpp.
   Same tests as Stage 4 (r -> infinity, wrong-orbit start from |6,6>+). r and kappa values are fixed after step 3's timing, before any run.

Checks done: spin6.hpp identities (scripts/test_spin6.cpp); V4 on the 2O orbit = 0.1361 (paper 0.136); random descents always reach +-2I;
jumps on/off agree (kappa=4, r=10: W .63784(25) / .63793(22); kappa=1.5, r=3 likewise); r=50000 reproduces the locked model;
faster exponentials and hop function give identical digits to the validated orbit_mixed.

## Fixed from the map (2026-12-22, before any scan run)
Map: hot and cold branches differ for every kappa from 2 to 40 (kappa=2 near beta 8.5; 3 near 7; 4 near 6.5; 6-20 near 6; 40 between 5.5 and 6), both volumes agree.
- kappa = 2, 3, 4, 6, 8, 12, 20, 40, 80 (rule 3).
- kappa=8: two branches at beta=6 only, so e_d = 0.137 (beta 5.5), e_o = 0.018 (beta 6.5). Rule 2 gives e0 = 0.036 0.050 0.064 0.078 0.091 0.105 0.119.
- a_init (starting slope, retuned by the program) = the beta where the branches split at that kappa: 8.5 7.0 6.5 6.0 6.0 6.0 5.75 5.75 5.75.
- **Added to rule 3, before data:** small kappa may lie outside the reach of a cubic. If the cubic has chi2/dof > 3, drop the smallest kappa and refit, until <= 3
  (at least 5 kappas kept). All steps are reported.
