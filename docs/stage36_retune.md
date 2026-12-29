# Stage 36: finer windows for Sigma(72x3) and Sigma(36x3) (12-28, started)
Aim: b about 6.0 inside the window (now 5.86 and 5.90), same rules as stage 29 (loops up to six links, no auxiliary variables, rectangle linear and >= 0). `stage36/run.sh`, `p36_a_desk.jobs`.
1. Ordered states under the present actions at the top of their windows (s = 1.10, 1.08 of FINAL): the known 4^4 and 3^4 states, and new ones by cooling. `scripts/comp_build.py` collects their loop averages.
2. The Sigma(36x3) action used unchanged for Sigma(72x3), hot and ordered starts.
3. `scripts/loop_opt.py` from the top of the present windows: chi22 -> .27, chi23 -> .215 (b = 6.0 is .266, .212) while the gap to the closest ordered state grows by .5 per step. ASSUMED gaps at the start: .1 for the known state (it is balanced slightly above that strength), .5 for cooled ones. LO_CMIN = .22.
Then the strict checks as before.

## First results (12-29, 3 am)
Sigma(72x3): the Sigma(36x3) action `stage29/FINAL_S108.txt` used UNCHANGED, 8^4, b from 2x2 / 2x3: s = .9 5.798(4)/5.799(7), .95 5.872(5)/5.874(6), 1 5.944(8)/5.949(13), 1.04 6.004(8)/6.011(15), 1.08 6.045(7)/6.044(11), 1.12 6.107(10)/6.123(12), 1.16 6.135(8)/6.146(12). The known 4^4 ordered state melts at 1, 1.08, 1.16. No ordered state found for the old action at s = 1.10 x 1.04 either (6 coolings). Strict checks running: `p36_b_desk.jobs`.
Sigma(36x3): `opt_S108A.log` lowers chi22 to .28-.29, chi23 to .20-.22, but with a NEGATIVE rectangle (-.3 to -.64, not reflection positive). Checks of iterations 13-29 with that coupling set to 0: `p36_b_lenore.jobs`. Second tuning with the rectangle off: `stage36/run2.sh`.
