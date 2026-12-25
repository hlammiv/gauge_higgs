# Stage 30: SU(2) groups, search for actions with a scaling regime (12-24)
`src/loopact.cpp` now takes 2T, 2O, 2I (template over N; SU(3) output bit-identical to the version used in stage 29; plaquette agrees with `heff` at beta 2.1). b = plain SU(2) coupling with the same chi(2,2) / chi(2,3) (12^4 table).

## Plain action (`p30_a.jobs`)
2O, beta 2.2-2.6: b 2.205/2.206, 2.306/2.307, 2.412/2.411, 2.517/2.516, 2.630/2.633 (12^4). 2I, 2.2-2.6: b 2.200/2.197 to 2.608/2.612 (8^4). 2T, 2.10, 2.15: b 2.166/2.165, 2.245/2.244 (12^4); hot starts at 2.20-2.24 give b 2.34-2.44 but are metastable.
Half-frozen 8^4 lattices: 2O unfrozen wins at 3.2, frozen at 3.3; 2I 5.8 / 6.0; 2T 2.16 / 2.18. So 2O, 2I: scaling with the plain action. 2T: stable only up to b about 2.26, needs tuning.
No crystals are expected for the plain action: the frozen state is its absolute minimum.
