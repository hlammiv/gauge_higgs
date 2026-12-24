# Stage 29: discrete action with short loops, tuned in its own ensemble (2026-12-24), group Sigma(36x3)

Goal: a pure discrete-link action with a scaling regime (equivalent plain SU(3) coupling b = 5.7-6.0 from Creutz ratios, before freezing).
Terms: plaquette, 1x2 rectangle, chair, parallelogram (all loops up to six links), each with functions Re, Re^2, Im^2, Re^3, delta(loop = 1) of Tr/3: 20 couplings.
Programs: `scripts/hfit.py` (one-link conditional fit), `src/looptune.cpp` (matches the averages of all terms in the action's own ensemble, Newton steps), `src/loopact.cpp` (simulation),
`scripts/tune_show.py`, `scripts/loopact_beq.py`. Targets: nearest elements h of full-theory configurations, 8^4, beta 5.7.

1. The full theory scales in h also at kappa 2.5 and 2: b = 5.69-5.73 from chi(2,2), 8^4, h plaquette .208 and .187 (kappa 3: .231).
2. Couplings from the one-link conditional fit (kappa 3), simulated: plaquette .11, freezes at 1.05 times the couplings. Not usable directly.
3. Plaquette functions only, tuned: (3.91, -2.6, .13, 1.18, .06) has plaquette .232 from hot starts; the -Re^2 term is what keeps it disordered. But chi(2,2) = 1.51(4) at scale 1, 1.19(1) at 1.2;
   frozen at 1.3 (hot starts). b < 4.5 throughout. Cold starts stay frozen at every scale from 1 up.
4. All loops up to six links: at kappa 3 and 2.5 the tuning runs into freezing. At kappa 2 it converges in three of six runs (no freezing in 60 iterations) and all matched averages agree with the full theory.
   Simulated on 8^4 with these couplings (hot): stable, plaquette .188-.189, but chi(2,2) = 1.08-1.13 where the full theory has .37: b < 4.5. At 1.02 times the couplings it freezes. Cold starts stay frozen.

Conclusion: matching all loops up to six links does not give scaling. The first loop that is not matched (2x2) is already wrong. The short-range one-link conditional of the exact action (stage 27/28) is not
captured by a sum of short single loops; larger loops or products are needed, or auxiliary variables. Not tested: loops of eight links, products of loops, the three larger groups.
Reflection positivity of the tuned couplings has not been checked.
