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

## Discrete links of the full theory reach SU(3) scaling: 12^4, 800 sweeps, one seed (`scripts/full_beq.py`)
Equivalent plain SU(3) coupling from Creutz ratios of the original links U and of the nearest group elements h alone. All points lie below the freezing line of the full theory.
```
group kappa beta | U: b from 2x2, 2x3 | h: b from 2x2, 2x3
S108    2.5   5.7 | 5.713(0.002) 5.712(0.003) | 5.700(0.005) 5.703(0.010)
S108    2.5     6 | 5.961(0.011) 5.937(0.013) | 5.929(0.015) 5.923(0.035)
S108      3   5.7 | 5.734(0.005) 5.734(0.006) | 5.722(0.005) 5.739(0.010)
S108      3  5.95 | 5.939(0.013) 5.920(0.018) | 5.893(0.014) 5.896(0.018)
S1080     4   5.7 | 5.700(0.001) 5.701(0.001) | 5.699(0.002) 5.701(0.002)
S1080     4     6 | 6.013(0.006) 6.017(0.007) | 6.011(0.008) 6.009(0.010)
S1080     5  5.65 | 5.670(0.001) 5.670(0.002) | 5.669(0.002) 5.672(0.002)
S216      3   5.7 | 5.699(0.002) 5.698(0.002) | 5.696(0.004) 5.694(0.005)
S216      3     6 | 5.980(0.008) 5.968(0.010) | 5.976(0.016) 5.926(0.019)
S216    3.5   5.7 | 5.711(0.002) 5.712(0.003) | 5.703(0.003) 5.703(0.006)
S216    3.5  5.95 | 5.958(0.005) 5.952(0.006) | 5.955(0.007) 5.950(0.014)
S648    3.5     6 | 6.007(0.004) 6.006(0.006) | 6.000(0.005) 6.005(0.011)
S648      4   5.7 | 5.719(0.002) 5.719(0.002) | 5.717(0.003) 5.715(0.003)
S648      4     6 | 6.033(0.004) 6.033(0.005) | 6.018(0.004) 6.023(0.007)
```
Same onset convention (5.7-6.0) and only loops up to 2x3, as before.

Final (20 runs, `stage28/sh_*.out`), mean KL in nats to the full answer:

| group | kappa | R = 0 | R = 1 | R = 2 | noise |
|---|---|---|---|---|---|
| S108 | 3 | 0.668 | 0.176 | 0.031 | 0.025 |
| S216 | 3.5 | 0.465 | 0.099 | 0.018 | 0.029 |
| S648 | 4 | 0.355 | 0.043 | 0.009 | 0.017 |
| S1080 | 5 | 0.170 | 0.017 | 0.005 | 0.009 |
