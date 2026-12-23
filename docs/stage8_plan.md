# Stage 8: does a real (6,0) potential give the same Sigma(1080) transition? Plan, 2026-12-22 7:30 pm, before production
Code and potential: `stage8_potential_su3.md` (V + 0.2 (1 - Re I3), strength r kappa).

**Pilot, seen before writing this** (3^4, kappa=20, beta=4.23):
- r = 30, 100, 300, 1000: cold starts stay ordered (plaquette .965-.967) and hot starts disordered (.31): the first-order transition is there at every r. 99-100% of sites have the Sigma(1080) shape.
- Difference of <V> between the phases, which sets the shift of beta_c: -4(4)e-5, -2(2)e-5, 0(1)e-5, 0.4(3)e-5. Zero within errors, so the shift is at most of order .01.
- Starts in the wrong shape (Sigma(72x3), x^6, (x^2+y^2+z^2)^3, random) at r=100, 300: all 8 reach the Sigma(1080) shape in 800 sweeps, V within 15% (r=300) and 40% (r=100) of the ordinary value.
  Their hopping term stays low (.6-.7 instead of .87-.89): neighbouring regions chose different Z3 phases of the Higgs and these domains do not heal. A limit of the test, not of the shape.

**Runs** (`scripts/stage8_jobs.sh`, 52 jobs, 1 thread each)
1. shift (36): kappa = 12, 20, 40 at the locked beta_c; r = 30 50 100 200 400 1000; cold and hot; 6^4; 400 + 3000 sweeps.
   beta_c(r) - beta_c(locked) = -(1/DeltaE) int_r^inf kappa (<V>_ord - <V>_dis) dr', done in u = 1/r with r^2 <V> difference fitted by a line in u (constant and quadratic as variants).
   Expected precision .002-.004.
2. shape (16): four wrong starts, kappa = 20, 40, r = 100, 300, 4^4.

**What counts**
- Pass: for r >= 100 the shift is within 2 sigma of zero, or shrinks from kappa=12 to 40 so that the kappa -> inf limit is unchanged; at least 14 of 16 wrong starts end with the near-orbit fraction > .95.
- Smallest r at which both phases keep the Sigma(1080) shape on > 95% of the sites is quoted.
- A run counts only if it stays in its phase (plaquette > .9 or < .5).
Cost: 1296 sites x .11 ms x 3400 sweeps = 8 min per shift job, about 5 core-hours; shape about .5. Total about 5.5 core-hours.
