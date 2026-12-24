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

## Fixed links: exact against LO and mean-field links (`src/cell_free.cpp`, `scripts/cell_orders.py`, `scripts/cell_mf.py`; 4^4, one or two disordered h per group)
Error of LO in the gap F(disordered) - F(frozen) grows much faster than 1/kappa^2 below kappa 12 (Sigma(72x3), beta 4: about kappa^-4). Links leave the parabolic region: (1 - r^4)/(c0/kappa) is 1.6-2.4 at kappa 4. A low fixed order in 1/kappa is not expected to work at kappa 3-5. The 1/kappa^2 terms themselves were not derived.
Mean-field links (each link exact in the self-consistent average field of its neighbours; CF_MF), beta 5.7: +6.6 % / +5.3 % / +2.4 % / +2.0 % at kappa 3 for Sigma(36, 72, 216, 360 x3), LO -28 / +14 / +12 / +22 %. LO is better at Sigma(36x3), kappa 5 (-1.3 against +3.2 %).

## Constraint (staple^2 remark corrected below): the action must lead to a usable Hamiltonian (user, 2026-12-24)
- Single-plaquette terms (any class function of h_p with positive character coefficients on temporal plaquettes): standard transfer matrix.
- staple^2 term, already at LO: for a SPATIAL link it multiplies the plaquettes before and after it in time, so it couples three time slices. No simple positive transfer matrix, as for improved actions with 2-step loops. Temporal links and purely spatial products are harmless (the latter diagonal in the group basis).
- Mean-field links: couple all links weakly, in time too. Good as a benchmark and to compute couplings, not as the final action.
- The full Higgs theory has nearest-neighbour coupling in time.
Order of attempts: (A) single-plaquette class function with couplings computed from the exact link fluctuations; (B) plus spatial products of two plaquettes sharing a link; (C) effective Hamiltonian directly: Kogut-Susskind + Higgs projected on the discrete states (Hermitian, local order by order).

Scope (user): the Hamiltonian items above are set aside. Goal: show systematically that the discrete groups can be brought into the scaling regime.

## One-link clusters: a local, reflection-positive, systematic scheme (2026-12-24)
S is linear in every M_l (four different links in a plaquette). Replace all M by the number r = <Re Tr M>/3 (exact at beta = 0), then correct for one link at a time, two links at a time, ...: a cluster expansion that ends at the exact F. After one-link clusters:

  weight[h] = exp(-3 beta r^4 sum_p Re Tr h_p/3) prod_l z_l,   z_l = int dM w(M) exp[(beta r^3/3) Re Tr(M A_l)],   A_l = staples times h_l, w = exp(2 kappa W) in the cell of 1

(up to a constant). Same range as LO; the expansion of ln z_l to second order in A gives back the LO form. `build/cell_free` with CF_ONE, `scripts/cell_mf.py one`. Gap F(disordered) - F(frozen), beta 5.7, 4^4, one disordered h per group:

| kappa | Sigma(36x3) | Sigma(72x3) | Sigma(216x3) | Sigma(360x3) |
|---|---|---|---|---|
| 5 | +1.9 % (LO -1.3) | +1.7 % (+10.8) | +1.9 % (+10.3) | +2.6 % (+14.0) |
| 4 | +1.5 % (-6.5) | +2.1 % (+16.2) | +3.2 % (+14.4) | +4.1 % (+20.7) |
| 3 | see cell_mf.py | see cell_mf.py | see cell_mf.py | +5.6 % (+22.2) |

**Reflection positivity (site reflection, plane through a time slice).** The only factors with links on both sides are the z_l of spatial links in the plane. There A = A_0 + A_+ + A_-, A_- the reflection of A_+, so z_l = int dM w(M) e^{(..)A_0} f_M(+) f_M(-), f_M(-) the reflection of f_M(+): a positive measure over products F Theta F. Hence positive for all beta, kappa. The plaquette factor lies on one side or in the plane; its sign does not matter.
LO: the staple^2 term of a spatial link in the plane gives + 2 b2 F_+ . F_-, b2 > 0, also positive. (Correction: the earlier remark that this term spoils a positive transfer matrix is too strong. It excludes a simple one-step transfer matrix; site reflection positivity, i.e. a positive two-step one, holds.)
Reflection through a plane between slices is not shown. Two-link clusters contain ratios z_ll'/(z_l z_l'): positivity is not automatic there.

**Simulation:** the M_l can be kept as auxiliary variables: positive joint weight, no tables, no sign problem.
