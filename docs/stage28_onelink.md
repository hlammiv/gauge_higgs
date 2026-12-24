# Stage 28: one-link cluster action as a simulation (2026-12-24)
Program `src/oneclu.cpp` (derivation: docs/stage27_nlo.md). Runs: stage28/, analysis `scripts/oneclu_line.py`, `oneclu_beq.py`, `oneclu_cmp.py`.

## Freezing line (free energies; 4^4 and 6^4 agree within .01). No fitted coupling.
| group | kappa: beta_c on 6^4 (difference to the full Higgs theory) |
|---|---|
| Sigma(36x3) | 5: 4.173 (+.3 %), 4: 4.802 (-.3 %), 3.5: 5.253 (-.7 %), 3: 5.746 (-5.5 %), 2.5: 6.29 (-19 %) |
| Sigma(72x3) | 5: 4.460 (-.4 %), 4: 5.203 (-1.9 %), 3.5: 5.684 (-6.5 %), 3: 6.245 (-17 %) |
| Sigma(216x3) | 5: 5.180 (-1.1 %), 4: 5.819 (-7.0 %), 3.5: 6.256 (-14 %), 3: 6.76 (-25 %) |
| Sigma(360x3) | 6: 5.116 (-.8 %), 5: 5.606 (-2.8 %), 4: 6.380 (-11 %), 3.5: 6.93 (-19 %) |

Crystals were not searched for.

## Scaling test: NOT passed (12^4, one seed)
Equivalent plain SU(3) coupling just below the freezing line: Sigma(36x3), Sigma(72x3) below 4.5; Sigma(216x3) at most 5.2; Sigma(360x3) 5.58 at kappa 4, beta 6.35 (freezing 6.38). High beta_c does not mean scaling.

## Where the scaling physics is (8^4, 200 sweeps, one seed)
Full theory, U = h M: loops of U and loops of the nearest elements h alone have the same Creutz ratios; the constant factor per link cancels.

| | chi(2,2) of U | of h, full theory | of h, one-link action | + plaquette clusters |
|---|---|---|---|---|
| Sigma(36x3), kappa 3, beta 5.7 | .380 | .369 | 1.29 | 1.36 |
| Sigma(72x3), 3.5, 5.6 | .446 | .453 | 1.21 | 1.24 |
| Sigma(216x3), 4, 5.7 | .362 | .359 | .90 | .90 |
| Sigma(360x3), 5, 5.5 | .538 | .536 | .83 | .85 |
| Sigma(360x3), 8, 4.6 | 1.02 | 1.03 | 1.06 | 1.04 |

So the exact discrete action (all M integrated out) has the scaling physics for all four groups; the one-link truncation loses it. The cluster of the four links of one plaquette is a correction of at most .14 per plaquette and does not help. Missing: the response of neighbouring links in DIFFERENT plaquettes to each other (two-link clusters with their staples).

## Range of the exact discrete action (`src/shells.cpp`, 6^4)
Full-theory configuration; all h fixed except one link. Exact conditional probability of that link, against the one where only the M within R plaquette shells fluctuate (others replaced by r). First trial, two links: Sigma(36x3), kappa 3, beta 5.7: KL .82 (R = 0), .10 (R = 1), .016 (R = 2), noise .025. Sigma(360x3), 5, 5.5: .15, .020, .015, noise .038. An update that carries U across cell borders is essential (without it repeats disagree by .8). More links: p28_sh.jobs.
