# Stage 27: beyond leading order (started 2026-12-24)
Question: is there a pure discrete-group action with a scaling regime for all seven groups?

## Leading order (LO) against the full Higgs theory (`scripts/heff_vs_full.py`)
Freezing line within 1 % for kappa above 4 (SU(2) groups), 8 (Sigma(36x3)), 10 (the other SU(3) groups); within 3 % above 2.5-3 and 6. LO always freezes too early: -14 % for Sigma(360x3) at kappa 5, -32 % at 3.5.
The full freezing line is above beta = 5.7 at these measured kappa: Sigma(36x3) <= 3, Sigma(72x3) <= 3.5, Sigma(216x3) <= 4, Sigma(360x3) <= 5. LO is off by 14-25 % there for the last three; for Sigma(36x3) it has no freezing line there.

## Exact single-link factor (`src/link_moments.cpp`, `scripts/link_moments_su2.py`, stage27/mom_*)
U = h M with h the nearest group element. Averaging the action over M at fixed h gives beta r^4, r = <Re Tr M>/N, to all orders in 1/kappa. LO uses 1 - c0/kappa. Sigma(360x3): r^4 = .728 at kappa 5 (LO .881), .641 at 4 (LO .852).

## Improved LO (`scripts/heff_improved.py`): b1 = beta r^4, b2 = beta^2 g0/kappa V, exact r and V, same two terms, no new runs
| | kappa | LO error | improved error |
|---|---|---|---|
| 2T | 3 | -2.9 % | +6.2 % |
| 2I | 3 | -4.4 % | +6.7 % |
| Sigma(36x3) | 8 | -1.6 % | +6.5 % |
| Sigma(72x3) | 6 | -7.3 % | +15.3 % |
| Sigma(216x3) | 6 | -6.6 % | +11.0 % |
| Sigma(360x3) | 6 | -7.8 % | +14.3 % |

Not an improvement: errors change sign and are larger. The full line lies between the two. LO works as well as it does partly because two errors cancel. Missing, at the same order 1/kappa^2: the plaquette term changes the link fluctuations (beta^2/kappa^2, beta^3/kappa^2). So a consistent next order needs all of these together; correcting the link factor alone is not enough.
Changing b1(beta, kappa), b2(beta, kappa) only relabels one fixed (b1, b2) plane. A group with no scaling region in it (Sigma(36x3), Sigma(72x3)) cannot get one that way: it needs NEW terms in the action.

## Terms at order 1/kappa^2
From -log < exp(-S) > over the link fluctuations w (S_n = part of S of order w^n): <S_4> and the anharmonic part of <S_2>; -1/2 <S_2 S_2>_c - <S_1 S_3>_c; +1/2 <S_1 S_1 S_2>_c (links coupled through a shared plaquette); -1/24 <S_1^4>_c (non-Gaussian weight).

## Plan
1. Before coding an update: at fixed h configurations (frozen, disordered, crystal) compute the exact free energy of the w integral by Monte Carlo and compare order by order. Shows at which kappa the next order is enough.
2. Then the action, its update, and the phase diagrams.
