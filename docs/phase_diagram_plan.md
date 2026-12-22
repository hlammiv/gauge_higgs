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
