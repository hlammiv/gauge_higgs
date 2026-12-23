# Stage 11 result: 2I with a potential, 8^3x16 (42 of 42 runs, 2026-12-23). NOT a clean pass
Shift Delta = beta_c(potential) - beta_c(locked):
| kappa | r=3 | r=10 | r=30 | r -> inf, line in 1/r from r=10, 30 |
|---|---|---|---|---|
| 8 | +.0331(13) | +.0311(37) | +.0150(8) | +.0070(22), 3.2 sigma |
| 20 | -.0076(7) | .0000(7) | +.0034(6) | +.0051(10), 5.0 sigma |
| 40 | -.0100(7) | -.0020(6) | +.0017(6) | +.0036(10), 3.6 sigma |

1. **Rule 2 FAILS**: the straight-line extrapolation in 1/r is not zero within 2 sigma at any kappa. r -> infinity is the locked model exactly (r = 50000 reproduced it, stage6_rules.md), so the likely reason is that
   r = 3 to 30 is too weak for a straight line, not that the limit is wrong. That is an explanation, not a test: r = 100 and 300 are needed.
   At r = 30 the shift is small and falls with kappa: .25%, .06%, .03% of beta_c.
2. **Amendment after seeing the data:** four of the 36 points, all at e0 = .105 (kappa=8, r=3; kappa=20, r=3 and 10; kappa=40, r=10), had no two phases in the box (all time slices alike) and are left out. Included, they add about +.04 to the mean with an error as large.
   kappa=8, r=10, e0=.105 kept (it has a slab, but tau = 261).
3. **Rule 3 (wrong starting shape) FAILS as written**, for a reason that is understood: phi and -phi are different, equally deep 2I vacua (the potential is even). On 8^3x16 the start breaks into regions of both kinds
   (31-54% of sites on +, 3-16% of links between unlike neighbours, checked in three 280-sweep repeats) that do not merge. Shape itself is right: 96-100% of sites within .9 overlap of a 2I orbit.
   On 6^4 all three wrong starts end in a single vacuum with the normal hopping and V. 2T does not have this problem (phi and -phi are on one orbit).
