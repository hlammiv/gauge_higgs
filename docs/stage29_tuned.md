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

## Larger groups and direct tuning (in progress, 12-24)
Same terms (loops up to six links), 8^4, hot starts, b from chi(2,2). Matching the full theory's short loops: Sigma(72x3) reaches 5.40 at 1.01 x the kappa 3.5 couplings (1.02 freezes); Sigma(216x3) 5.40 (kappa 4 targets). An early version of `looptune` used 20 sweeps for a 20x20 covariance; fixed (running average).
`scripts/loop_opt.py` lowers chi(2,2) directly at fixed estimated free-energy distance to the frozen state. Sigma(360x3), chi(2,2) by step: .763 .717 .655 .603 .524 .418 .319 (full theory .37).
Longer runs: step 6 freezes on 8^4 in all three copies; step 5 steady so far. Cold starts stay frozen at every coupling tested: equilibrium of the unfrozen phase not established. Limits set by the user: no auxiliary variables, no loops beyond six links.

## Sigma(360x3): scaling action with the unfrozen phase preferred over the frozen one
- Step 5.5 of the direct tuning: b = 5.74, 5.73 (2x2), 5.72, 5.72 (2x3), 8^4, 3000 sweeps, but metastable: free energy (`scripts/loop_fe.py`, 4^4) favours the frozen state by 1.8 per site, and on a lattice started half frozen (6^4) the frozen half takes over.
- `LO_MARGIN=1` in `loop_opt.py`: raises the free-energy distance at chi22 -> .37. Mostly penalties on loops equal to 1 (delta terms). Log `stage29/opt_mA.log`.
- Iteration 15 of that run, all couplings times s; b from 8^4 hot starts; last column: 6^4 lattice started half frozen

| s | b from 2x2 | b from 2x3 | half-frozen start |
|---|---|---|---|
| .90 | 5.617(3) | 5.621(4) | melts |
| .93 | 5.667(2) | 5.675(3) | melts |
| .96 | 5.698(3) | 5.703(5) | melts, same plaquette as hot start |
| 1.00 | 5.741(6) | 5.747(11) | not run (iteration 6 at 1.00: stuck) |

Open: other ordered states (crystals; delta penalties could favour them), window in b, 12^4, reflection positivity with these penalties, milder penalties.
