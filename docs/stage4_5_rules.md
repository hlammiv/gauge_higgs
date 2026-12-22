# Stage 4, Stage 5 and second-locator rules (2026-12-22, written before any production run of these stages)

Short tests seen before writing this: orbit_pot at beta=1.8, L=4 (r=0.25, 3 stay on the U(1) orbit when started there, r=10, 30 return to 2T);
8^3x16 single points to time the code; su2_loops at kappa=8 and inf, beta=1.6, 2.0 (SAME beta, not matched); su2_muca L=4 (2 seeds: pure 2.1568(3)), one L=6 pure run (one crossing in 250k sweeps) and one L=5 run each for pure and kappa=8.

## Stage 4: does the potential select 2T by itself?
S as orbit_mixed, but phi_x is a free real spin-3 unit vector with f2 V2(phi), f2 = r kappa. r = 3, 10, 30; kappa = 8, 20, 40; 8^3x16 and 12^3x24;
e0 = 0.15 ... 0.35 (beyond 0.35 the locked runs have no slab). Plateau rule as Stage 3. 12^3x24 is quoted, L=8 is the volume check.
Delta(kappa, r) = beta_c(kappa, r) - beta_c(locked, kappa).
- A: at each kappa, Delta -> 0 as r -> infinity: quadratic in 1/r through three r; error = propagated (+) |quadratic - line through r = 10, 30|. Pass: within 2 sigma.
- B: at each r, Delta -> 0 as kappa -> infinity: quadratic in 1/kappa; error = propagated (+) |quadratic - line through kappa = 20, 40|. Pass: within 2 sigma.
- Orbit check: 9 runs started on the U(1) orbit. A (kappa, r) counts as "selects 2T" only if V2 agrees with the normal start; otherwise it is reported as
  not established (two long-lived orbits), whatever its beta_c.

## Stage 5: Wilson loops at matched coupling, 8^4
beta = beta_H beta_c(kappa)/2.15458, with the measured Stage 3 beta_c(kappa) and no other tuning; beta_H = 1.6, 1.8, 2.0, 2.1 (hot start, confined side), 2.2, 2.4 (cold,
frozen side); kappa = 8, 12, 20, 40, 80 and pure 2T; two seeds. Observables: W(1,1), W(1,2), W(2,2) of the projected links (nearest 2T element, gauge invariant), and the
Creutz ratio chi(2,2) of the full links. Extrapolation: quadratic in 1/kappa, all kappa; error includes the error of beta_c(kappa) through dO/dbeta.
Pass: each within 2 sigma of pure 2T, allowing the expected 1 in 20 of 24 outside. The size of the 1/kappa difference at finite kappa is reported whatever it is.

## Second locator on SU(2)
Multicanonical, L^4, equal weight with W_ord = 244 W_dis (244 = number of commuting quadruples of 2T / 24, computed). kappa = 8, 20 and pure 2T.
Compare the largest volume that tunnels at least 10 times per seed with the mixed-phase value. Agreement is judged with the L-to-L shift as systematic error.
L=4, 5: six seeds each; L=6: two long exploratory seeds per kappa, used only if they pass the 10-crossing rule.
