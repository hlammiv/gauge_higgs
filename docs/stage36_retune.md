# Stage 36: finer windows for Sigma(72x3) and Sigma(36x3) (12-28, started)
Aim: b about 6.0 inside the window (now 5.86 and 5.90), same rules as stage 29 (loops up to six links, no auxiliary variables, rectangle linear and >= 0). `stage36/run.sh`, `p36_a_desk.jobs`.
1. Ordered states under the present actions at the top of their windows (s = 1.10, 1.08 of FINAL): the known 4^4 and 3^4 states, and new ones by cooling. `scripts/comp_build.py` collects their loop averages.
2. The Sigma(36x3) action used unchanged for Sigma(72x3), hot and ordered starts.
3. `scripts/loop_opt.py` from the top of the present windows: chi22 -> .27, chi23 -> .215 (b = 6.0 is .266, .212) while the gap to the closest ordered state grows by .5 per step. ASSUMED gaps at the start: .1 for the known state (it is balanced slightly above that strength), .5 for cooled ones. LO_CMIN = .22.
Then the strict checks as before.

## First results (12-29, 3 am)
Sigma(72x3): the Sigma(36x3) action `stage29/FINAL_S108.txt` used UNCHANGED, 8^4, b from 2x2 / 2x3: s = .9 5.798(4)/5.799(7), .95 5.872(5)/5.874(6), 1 5.944(8)/5.949(13), 1.04 6.004(8)/6.011(15), 1.08 6.045(7)/6.044(11), 1.12 6.107(10)/6.123(12), 1.16 6.135(8)/6.146(12). The known 4^4 ordered state melts at 1, 1.08, 1.16. No ordered state found for the old action at s = 1.10 x 1.04 either (6 coolings). Strict checks running: `p36_b_desk.jobs`.
Sigma(36x3): `opt_S108A.log` lowers chi22 to .28-.29, chi23 to .20-.22, but with a NEGATIVE rectangle (-.3 to -.64, not reflection positive). Checks of iterations 13-29 with that coupling set to 0: `p36_b_lenore.jobs`. Second tuning with the rectangle off: `stage36/run2.sh`.

## Sigma(72x3): PASS with the Sigma(36x3) action (`stage36/FINAL_S216.txt` = `stage29/FINAL_S108.txt`; the old one stays in stage29), window s = .9 to 1.2, b 5.79 to 6.15
- 12^4, b 2x2 / 2x3: .9 5.790(1)/5.796(2), 1 5.947(4)/5.954(4), 1.08 6.066(4)/6.073(7), 1.16 6.124(5)/6.113(8), 1.2 6.162(5)/6.144(7). 8^4: 1.2 6.168/6.163, 1.25 6.261/6.270, 1.3 6.247/6.218 (no longer rising).
- Eight fresh coolings (3^4, 4^4) melt at 1, 1.16, 1.25. Known 3^4 state melts at 1, 1.16, 1.25.
- Known 4^4 state, whole 8^4 lattice: melts at 1, 1.08, 1.16, 1.2 (after about 1800 sweeps), stays at 1.25, 1.3. Half this state, half unfrozen: 18 of 18 melt within 300 sweeps, s = 1 to 1.25 (slab only 4 thick).
- Free energy: unfrozen above frozen by 10.9 (s = 1), 11.8 (1.2) per site, frozen side without excitations. Half-frozen 6^4 lattices do not move (6000 sweeps), as before.
## Sigma(36x3): iterations 13-29 of opt_S108A with the rectangle set to 0: ALL FAIL (known ordered states stay; b falls with s; hot starts still drifting after 5500 sweeps).
## Sigma(36x3), rectangle held at 0 (reflection positive)
- `opt_S108B.log`: steps 11-35 melt everything. Step 11 (`b11_S108.txt`): ratios agree (.9 5.675/5.672, 1 5.780/5.770, 1.08 5.833/5.835), settles within a few hundred sweeps, but b has its maximum there (5.82/5.80 at 1.15, falling beyond). Later steps: ratios disagree by .05-.15.
- `opt_S108C.log`, continued from step 11 at fixed gap: steps 3-9 checked (`p36_g_*.jobs`, 8^4, 2000 + 5000 sweeps), known ordered states melt in all, s = 1 and 1.08. b 2x2/2x3: step 3: .92 5.793/5.766, 1 5.848/5.809, 1.08 5.935(23)/5.871(16); step 5: 1 6.006(17)/5.906(19); step 7: .92 5.989(12)/5.875(13), 1 6.197(20)/6.028(22), 1.08 6.150/5.935; step 9: 1.08 6.195(28)/5.984(19).
  Steps 5-9 reach finer spacing but the two short-distance ratios differ by .1-.2: short-distance artefact or no scaling, to be decided by a long-distance ratio (T_c/sqrt(sigma)).
- Remaining checks of steps 3 and 7: `p36_h_lenore.jobs`.
