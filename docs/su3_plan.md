# SU(3) (and 2O): code design and plan. Only Sigma(1080) is active now.

## Model and code
S = beta sum_p (1 - Re Tr U_p/3) - 2 kappa sum_links W(U), W(U) = Re <phi_0|D^(p,q)(U)|phi_0>. Links only, unitary gauge, Higgs locked to the orbit of phi_0.
- `src/orbit/orbit_su3.hpp`: one class for every subgroup. W is a sum over dim(p,q) fixed points of the H-invariant polynomial. **A new subgroup is one line in `group_spec()`** (generators + irrep); the code refuses to start if the singlet is not unique.
- `src/orbit_mixed_su3.cpp`: same mixed-phase locator, options and output columns as the SU(2) code, so job scripts and fits carry over.
- `scripts/build_su3.sh`; tests `scripts/test_orbit3.cpp`, `test_orbit3b.cpp`, `test_orbit3c.cpp`.

| Name | Group | Higgs irrep | dim | complex? | W tested | simulation tested |
|---|---|---|---|---|---|---|
| S1080 | Sigma(360x3) | (6,0) | 28 | yes | yes | yes (short) |
| S648 | Sigma(216x3) | (3,3) | 64 | no | yes | no |
| S216 | Sigma(72x3) | (4,1) | 35 | yes | yes | no |
| S108 | Sigma(36x3) | (2,2) | 27 | no | yes | no |
| 2O | in SU(2) | j=4 | 9 | no | existing `orbit_mixed` | earlier code |

## Tests passed (2026-12-22)
- W equals the group average of the character for all four groups (1e-14), and the older general-representation code for (6,0) (3e-15). W(hU) = W(U).
- 400 random climbs per group all end in H itself: phi_0 is fixed by exactly H. Curvature at U=1 is C2/16 in all 8 directions.
- H heatbath: mean and second moment against the exact sum.
- Sigma(1080) runs: <W> at beta=0 agrees with one-link sampling (kappa .5, 1, 2); kappa=0 plaquette at beta=1 and 5.5 the same with and without H jumps; at kappa=3, beta=2.5 plaquette .16621(14) vs .16622(21) and W .1577(9) vs .1569(8) with and without jumps. Repeated after the speed-up.
- First-order jump seen at kappa = 5, 10, 20 on 3^3x6 (plaquette about .3 to .95); mixed-phase slab forms.

## Rules
- Pure Sigma(1080) (OM_PURE) is not run until the blind kappa -> infinity value is committed, and then only after asking.
- Published freezing couplings are not used to choose windows. (3^3x6 tests are for code only and are not used in any fit.)

## Steps for Sigma(1080), each needing approval
1. DONE: coarse map, 4^3x8 and 6^3x12, kappa 5 to 80: find where the line is and which e0 have a flat plateau.
2. DONE, see `stage7_rules.md`: the mixed-phase locator fails here (no plateau); scan with free-energy matching on 6^4 and 8^4 instead. Expected leading shift of beta_c:
3. Commit blind value; ask; pure Sigma(1080) with the same locator.
4. Restore the potential with couplings where Sigma(1080) is the global minimum. That irrep also has a Sigma(72x3) singlet, and the complex field has a global U(1) phase that the locked model leaves out.
5. beta_1 < 0 term and the physics comparison with SU(3): plain Wilson freezes before scaling.

## Later
- 2O: needs only job lists for the locked line; spin-4 versions of the beta=infinity and potential codes.
- S108, S216, S648: short simulation tests, then steps 1-3. S648 is the slowest (W about 5x Sigma(1080)).
- Shared: second (multicanonical) locator and Wilson loops for SU(3), taking the group from the same table; hom counts for the Sigma groups.

## Cost
About 4.3 us per link update on a loaded lenore thread (was 8.5): special form of the (6,0) polynomial (Higgs term 700 -> 220 ns, used only if it reproduces the general form at start-up) and single-precision group sums (4600 -> 1900 ns; relative error of a probability about 1e-6).
- Map (`scripts/stage7_jobs.sh map`, 84 jobs, kappa 3-80, e0 .1-.6, 4^3x8 and 6^3x12): about 8.5 core-hours.
- 12^3x24 is about 0.7 s/sweep; a 2I-sized scan (126 jobs) about 220 core-hours, 7-8 h on 30 threads.
