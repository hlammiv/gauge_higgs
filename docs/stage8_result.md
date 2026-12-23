# Stage 8 result: Sigma(1080) with a real (6,0) potential (52 of 52 runs, 2026-12-22). PASS by the shrinking-shift rule
Shift beta_c(r) - beta_c(locked), 6^4, potential strength r kappa (line in 1/r; error of the fit only):
| kappa | r=30 | r=100 | r=400 |
|---|---|---|---|
| 12 | -.065(3) (but only 40% of sites near the Sigma(1080) orbit) | -.0229(17) | -.0060(5) |
| 20 | -.006(3) | -.0016(17) | -.0004(5) |
| 40 | .000(3) | .000(1) | .0000(4) |

- kappa = 12 is NOT zero within 2 sigma for r = 100 to 400; it passes only because the shift is gone at kappa = 20 and 40, so the kappa -> infinity limit is unchanged. Fit variants: r=100, kappa=40 gives -.006(3) with three terms.
- Both phases have > 95% of sites near the orbit: r >= 100 at kappa = 12, r >= 30 at kappa = 20 and 40.
- Wrong-shape starts: 16 of 16 end near the Sigma(1080) orbit (.984 to 1.000), 4^4. As in the pilot, regions with different Z3 phases do not merge (low hopping), so this tests the shape only.
- All runs stayed in their phase. V was printed to 6 digits, which limits r >= 400; included in the errors.
