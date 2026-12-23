# Stage 9: at which kappa do three regimes become two? (written 2026-12-22, before any production run)
**Question.** Below the freezing line the theory is confined. Does that region still contain a part that behaves like continuum SU(N) (scaling), or does freezing come first?
**Method.** At (kappa, beta) just below the line, measure Wilson loops up to 4x4 on 12^4. Find the plain SU(2) or SU(3) coupling b_eq with the same loops on the same lattice.
No scale setting or gradient flow is needed. Scaling is taken to start at b = 2.2 to 2.3 for SU(2) and 5.7 to 6.0 for SU(3).

**Rules**
1. Quoted b_eq is from chi(2,2). W11, W22, W33, chi(2,3), chi(3,3) are checks. If they give different b_eq beyond 2 sigma and beyond 0.03 (SU2) or 0.05 (SU3), the point is reported as "no single equivalent coupling", not averaged.
2. Edge value b_edge(kappa) = b_eq extrapolated linearly in beta to the line from the two highest beta.
3. kappa* = where b_edge crosses the start of scaling. Quote the interval given by the two ends of the start range. b_edge above the range at every kappa, including pure H, means three regimes always.
4. Runs whose W22 jumps to the frozen value are dropped and listed.
5. **No pure Sigma(1080) here.** The kappa = 4 and 4.5 line positions are extrapolated (7.2, 6.3); if the phase-diagram runs move them, those beta are compared with the measured line.
6. b_eq says the short and medium loops agree with SU(N). It is not a continuum extrapolation.

**Runs:** `scripts/stage9_jobs.py` -> `p9.jobs`, 174 one-thread jobs, about 26 core-hours at desktop speed. Analysis: `scripts/stage9_analyze.py`.

**Pilots (8^4 for SU(3), 12^4 for SU(2), one short run each)**
| point | b_eq | shift |
|---|---|---|
| Sigma(1080) kappa=5, beta=5.6 | 5.62 | +.02 |
| Sigma(1080) kappa=4.5, beta=6.0 | 5.99 (chi22) | -.01 |
| 2I kappa=6, beta=2.4 | 2.399 | 0 |
| 2T kappa=6, beta=2.3 | about 2.42 (by hand from W11, W22) | +.12 |

**Code checks (`src/su3_loops.cpp`):** plain SU(3) 8^4 beta=5.7: plaquette .5493(2), literature .5492; 12^4 beta=6.0: .5945(2) and .5936(1) from 40-sweep warm-ups, literature .5937 (production uses 400).
Sigma(1080) kappa=5, beta=5: .4004(3), older code .4006(2). kappa=3, beta=2.5: .1656(2) and .1659(2), older code .1661(1). SU(2) code at kappa=0: .6300 at 2.4 as known, same from the 2T and 2I binaries.

**Started 2026-12-22 19:46** on lenore (83 jobs: SU(3), Sigma(1080), 2T seed 1), desktop (40: 2I), loranne (51: SU(2), 2T seed 2). `scripts/guard.sh` pauses loop jobs whenever the blind scan needs the threads.
Scan units 6:15, 6:28, 6:60 were moved from loranne to the desktop. Same seeds, same settings; no scan result had been seen.
