# SU(2) + spin-3 Higgs, orbit-locked: completing the (beta, kappa) phase diagram (2026-12-22, before production)

Argument: the Higgs is centre-blind, so fundamental Wilson loops are not screened and the confined and frozen (deconfined 2T) phases differ by the Z2 centre
(1-form) symmetry. A line ending at a critical point is then impossible; it must run from (beta_c(2T), kappa = inf) to (beta = inf, kappa_c), where kappa_c is
the ordering transition of the spin model with phi_x on SU(2)/2T. This contradicts the "critical endpoint" in the older notes.
Exploratory tests seen (short, L = 4-8): spin model orders at kappa ~ 0.505; at kappa=1 the jump is at beta 6-7; at beta=8 it is at kappa ~ 0.85-0.9.

- spin (54 jobs): kappa_c from the Binder ratio crossing of |M| (1.0 ordered, 9/7 disordered for 7 components), L = 8, 12, 16; hot/cold and energy histograms for the order.
- ramp (28 jobs): kappa ramps at fixed beta = 3 ... 12, uniform step 0.05, hot and cold, L = 8, 12. Midpoint of the jump = line; half the hot-cold interval = error.
- poly (54 jobs): |P| for L = 8, 12, 16 at beta/beta_c = 0.8 ... 1.3, kappa = 4, 8, 20. Confined: falls with volume. Deconfined: constant. Not used at beta > 2.9, where the
  confined side is a tiny physical box.
- afterwards: mixed-phase beta_c at kappa = 1.5, 2, 2.5, 3 with e0 grids set by the rule of docs/stage6_rules.md from these ramps.

# Same for 2I (spin-6 Higgs, orbit-locked), before production
Short tests seen (L = 4, 6, 8): spin model orders between kappa 0.56 and 0.60 with a large energy jump (0.13 to 0.55 at L=6) and hysteresis, so first order already at
beta = inf; kappa=1 jump at beta 16-20; beta=12 jump at kappa 1.3-1.5.
- spin (81 jobs): kappa 0.560 ... 0.600, L = 6, 8, 12, hot, cold and slab (half ordered) starts. kappa_c = where slab runs switch from disordering to ordering.
- ramp (28 jobs): beta = 7 ... 24, kappa 0.5 ... 3.4 step 0.05, hot and cold, L = 6, 8. Midpoint = line, half the hot-cold interval = error.
- poly (24 jobs): kappa = 8, 20; beta = 2.0, 2.2 (confined) and 6.4, 7.0 (frozen); L = 8, 12, 16.
  |P| CANNOT test the confined side near the 2I line (beta ~ 6): SU(2) there is so weakly coupled that every affordable lattice is far smaller than the confinement scale
  (test: |P| = 0.43 at beta=5.5, L=8). Confinement there rests on the absence of any transition between beta = 2.2 and the line, checked by the Stage 6 map and ramps.

# Same for Sigma(1080) ((6,0) Higgs, orbit-locked), before production (2026-12-22)
Short tests seen: beta = inf model (L=6, 8, half-ordered starts) orders between kappa 1.60 and 1.70 with E = .07 to .6; at 1.65 the starts stay half ordered.
Known line: kappa = 5 at beta 5.77 up to kappa = inf (stage 7). `scripts/phase1080_jobs.sh`:
- ramp (28 jobs): beta = 6 ... 24, kappa 1.2 ... 5 step 0.1, hot and cold, L = 4, 6. Middle of the hot-cold interval = line, half of it = error.
- poly (12 jobs): |P| at kappa = 8, 20 on both sides of the line, L = 4, 6, 8.  - spin (32 jobs): kappa 1.61 ... 1.69 half-ordered starts, L = 6, 8, two seeds.
