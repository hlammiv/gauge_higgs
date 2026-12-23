# Stage 12 BLIND result: SU(2) + spin-4 Higgs -> 2O, kappa -> infinity (2026-12-23, 1:15 am). Committed BEFORE any pure-2O run
**beta_c(kappa -> infinity) = 3.1862(27)** (8^4, quartic in 1/kappa, kappa = 8-160, fixed rule in stage12_2O_plan.md; no gap correction needed, no phase jumps).
- The error is almost all volume: 8^4 lies .0026(3) below 6^4 at every kappa. The same drift is expected in pure 2O, so the comparison on the same lattice is much sharper:
  **secondary prediction for pure 2O on 8^4: 3.1862(8)** (fit (+) |quartic-cubic|). It is stated here, before the pure runs.
- Next: ti_pure.py 2O, 6^4 (20000 sweeps) and 8^4 (10000), beta* = 3.1862, beta0 = 8.8, 18 nodes. Match = within 2 sigma of the main value.
```
L=6: 11 kappas
 high: 88 integrand values, chi2/dof by terms 0.81 0.76 0.75 0.76 0.76 0.76 0.70 0.70 0.69 used 1
  L=6 kappa=8     K=0.74295(0.00042,0.00048) DeltaE=0.8605 beta_c=3.38129(0.00121) 
  L=6 kappa=10    K=0.59337(0.00027,0.00074) DeltaE=0.9006 beta_c=3.33634(0.00135) 
  L=6 kappa=12    K=0.49413(0.00019,0.00072) DeltaE=0.9239 beta_c=3.30895(0.00124) 
  L=6 kappa=15    K=0.39515(0.00012,0.00059) DeltaE=0.9482 beta_c=3.28342(0.00107) 
  L=6 kappa=20    K=0.29635(0.00007,0.00041) DeltaE=0.9697 beta_c=3.25827(0.00095) 
  L=6 kappa=28    K=0.21173(0.00003,0.00024) DeltaE=0.9892 beta_c=3.23641(0.00083) 
  L=6 kappa=40    K=0.14827(0.00002,0.00013) DeltaE=1.0088 beta_c=3.22235(0.00081) 
  L=6 kappa=60    K=0.09889(0.00001,0.00006) DeltaE=1.0184 beta_c=3.20979(0.00078) 
  L=6 kappa=80    K=0.07418(0.00000,0.00004) DeltaE=1.0220 beta_c=3.20464(0.00083) 
  L=6 kappa=120   K=0.04947(0.00000,0.00002) DeltaE=1.0234 beta_c=3.19783(0.00084) 
  L=6 kappa=160   K=0.03711(0.00000,0.00001) DeltaE=1.0307 beta_c=3.19657(0.00078) 
L=8: 11 kappas
 high: 88 integrand values, chi2/dof by terms 1.30 1.29 1.30 1.31 1.31 1.33 1.34 1.34 1.30 used 1
  L=8 kappa=8     K=0.74295(0.00027,0.00019) DeltaE=0.8625 beta_c=3.37592(0.00067) 
  L=8 kappa=10    K=0.59338(0.00017,0.00029) DeltaE=0.8993 beta_c=3.33186(0.00061) 
  L=8 kappa=12    K=0.49413(0.00012,0.00028) DeltaE=0.9250 beta_c=3.30559(0.00058) 
  L=8 kappa=15    K=0.39515(0.00008,0.00023) DeltaE=0.9481 beta_c=3.27974(0.00056) 
  L=8 kappa=20    K=0.29635(0.00004,0.00016) DeltaE=0.9707 beta_c=3.25520(0.00049) 
  L=8 kappa=28    K=0.21173(0.00002,0.00009) DeltaE=0.9918 beta_c=3.23367(0.00048) 
  L=8 kappa=40    K=0.14827(0.00001,0.00005) DeltaE=1.0063 beta_c=3.21978(0.00043) 
  L=8 kappa=60    K=0.09889(0.00000,0.00002) DeltaE=1.0180 beta_c=3.20798(0.00040) 
  L=8 kappa=80    K=0.07418(0.00000,0.00001) DeltaE=1.0222 beta_c=3.20268(0.00042) 
  L=8 kappa=120   K=0.04947(0.00000,0.00001) DeltaE=1.0291 beta_c=3.19694(0.00042) 
  L=8 kappa=160   K=0.03711(0.00000,0.00000) DeltaE=1.0302 beta_c=3.19403(0.00041) 
mean 8^4-6^4 shift -0.00262(0.00031)
kappa>=8: quartic 3.18620 +- 0.00274 [fit 0.00069, |quartic-cubic| 0.00040, L 0.00262] c=0.397; chi2/dof quartic 0.72 cubic 0.70 quadratic 0.86; cubic 3.18580 <== RESULT BY THE RULE
kappa>=10: quartic 3.18572 +- 0.00278 [fit 0.00084, |quartic-cubic| 0.00039, L 0.00262] c=0.423; chi2/dof quartic 0.66 cubic 0.61 quadratic 0.54; cubic 3.18611 
kappa>=12: quartic 3.18546 +- 0.00287 [fit 0.00103, |quartic-cubic| 0.00053, L 0.00262] c=0.439; chi2/dof quartic 0.78 cubic 0.71 quadratic 0.59; cubic 3.18599 
kappa>=15: quartic 3.18456 +- 0.00325 [fit 0.00142, |quartic-cubic| 0.00131, L 0.00262] c=0.500; chi2/dof quartic 0.76 cubic 0.87 quadratic 0.71; cubic 3.18587 
kappa>=20: quartic 3.18680 +- 0.00402 [fit 0.00238, |quartic-cubic| 0.00190, L 0.00262] c=0.324; chi2/dof quartic 0.45 cubic 0.57 quadratic 0.88; cubic 3.18490 
```
