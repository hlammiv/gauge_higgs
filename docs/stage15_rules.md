# Stage 15: the remaining SU(3) subgroups, blind (rules written 2026-12-23, 2:05 am, before any scan)
| Name | Group | Higgs irrep | dim | C2 | order | beta0 |
|---|---|---|---|---|---|---|
| S108 | Sigma(36x3) | (2,2) | 27 | 8 | 108 | 6 |
| S180 | Sigma(60) x Z3 | (3,3) | 64 | 15 | 180 | 8 |
| S216 | Sigma(72x3) | (4,1) | 35 | 12 | 216 | 6.5 |
| S504 | Sigma(168) x Z3 | (6,0) | 28 | 18 | 504 | 8 |
| S648 | Sigma(216x3) | (3,3) | 64 | 15 | 648 | 8 |

With 2T, 2O, 2I and Sigma(1080) this is every exceptional subgroup of SU(2) and SU(3) that contains the centre. The infinite families (Q8, binary dihedral, Delta(3n^2), Delta(6n^2)) are not included.
S180 and S504 are not in our paper's table; the code was added tonight. Checks: closure and order; unique singlet; W = character average (1e-15); 400 random climbs end only in H; curvature C2/16 in all directions, except S180,
where <T_a^2> = .9 in 5 directions and 3.5 in 3 (the Gaussian part of K uses these two values).

**No pure run of a group before its blind value is committed as docs/stage15_blind_<G>.md** (ti_pure.py refuses). No published freezing coupling is used.

Runs (locked Higgs model only, free-energy locator ti_betac.py):
- kappa = 8 10 12 15 20 28 40 60 80 120 160 on 6^4 (2000 sweeps, kappa integral 4000) and 8^4 (1500, 4000), 18 nodes per beta integral.
- beta* = parabola in 1/kappa through three 6^4 pilots (500 sweeps, kappa = 8, 20, 80). If a branch leaves its phase (jump in a_dis or a_ord) the unit is rerun at another beta*.
Analysis (scripts/global_analyze.py), as for the second Sigma(1080) prediction:
1. K: one fit per lattice of all integrand values with 1/kappa' <= 1/8, terms = first with chi2/dof < 1.5, error = fit (+) one more term.
2. If |beta_c - beta*| > .02: measure the gap half way and at the estimate and integrate it.
3. Quartic in 1/kappa on 8^4; while chi2/dof > 3 drop the smallest kappa (at least 7 kept). Error = fit (+) |quartic - cubic| (+) mean 8^4 - 6^4 shift.
4. Commit, then ti_pure.py on 6^4 and 8^4 with beta* = the prediction. Match = within 2 sigma (error of both sides).

**Amendment, 2026-12-23, about 8:50 am:** S504 and S180 were stopped at the user's request ("they have bigger problems") after 10 and 8 of 11 points on 8^4 (all 11 on 6^4). No kappa -> infinity value was extracted or committed and no pure run was made. The partial files are kept in stage15/.
