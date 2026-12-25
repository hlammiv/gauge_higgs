# Stage 30: SU(2) groups, search for actions with a scaling regime (12-24)
`src/loopact.cpp` now takes 2T, 2O, 2I (template over N; SU(3) output bit-identical to the version used in stage 29; plaquette agrees with `heff` at beta 2.1). b = plain SU(2) coupling with the same chi(2,2) / chi(2,3) (12^4 table).

## Plain action (`p30_a.jobs`)
2O, beta 2.2-2.6: b 2.205/2.206, 2.306/2.307, 2.412/2.411, 2.517/2.516, 2.630/2.633 (12^4). 2I, 2.2-2.6: b 2.200/2.197 to 2.608/2.612 (8^4). 2T, 2.10, 2.15: b 2.166/2.165, 2.245/2.244 (12^4); hot starts at 2.20-2.24 give b 2.34-2.44 but are metastable.
Half-frozen 8^4 lattices: 2O unfrozen wins at 3.2, frozen at 3.3; 2I 5.8 / 6.0; 2T 2.16 / 2.18. So 2O, 2I: scaling with the plain action. 2T: stable only up to b about 2.26, needs tuning.
No crystals are expected for the plain action: the frozen state is its absolute minimum.

## 2T, six-link action: PASS (`stage30/FINAL_2T.txt` = `opt_2Tb.log` iteration 12)
Tuned with `scripts/loop_opt.py` from the plain action (`LO_BOTH`), targets b 2.30 (run a) and 2.35 (run b); reached after about 10 iterations. Six points (a 4, 8, 13; b 6, 12, 18) all pass at s = 1-1.08 (half-frozen) and three coolings each at s = 1 (`p30_b1/b2`). Rectangle .0227, linear, positive: site-reflection positive (exp(c Re Tr) with c >= 0 is positive definite).
| s | b(2x2)/b(2x3), 12^4 |
|---|---|
| .92 | 2.263(1)/2.264(2) |
| .96 | 2.307(1)/2.308(1) |
| 1 | 2.348(1)/2.350(1) |
| 1.08 | 2.407(2)/2.406(2) |
| 1.16 | 2.460(2)/2.458(3) |
| 1.24 | 2.498(1)/2.495(1) |
| 1.32 | 2.527(2)/2.511(3) |
8^4 agrees within .01-.03. Half-frozen 8^4 lattices melt at every s from .92 to 1.32. Crystals: six more coolings (3^4, 4^4, 5^4; plaquette .75-.79) melt at s = 1; two 4^4 crystals, full and half/half, melt at 1.08-1.32. Free energy: unfrozen better than frozen by 6.2 (s = 1) to 6.7 (1.32) per site. Data: `p30_c1/c2.jobs`.

## All seven groups
| group | action | window b |
|---|---|---|
| 2T | six-link | 2.26-2.5 |
| 2O | plain | 2.20-2.63 measured, freezes at 3.2-3.3 |
| 2I | plain | 2.20-2.61 measured, freezes at 5.8-6.0 |
| Sigma(36x3) | six-link | 5.75-5.90 |
| Sigma(72x3) | six-link | 5.69-5.86 |
| Sigma(216x3) | six-link | 5.78-5.92 |
| Sigma(360x3) | six-link | 5.78-6.0 |
