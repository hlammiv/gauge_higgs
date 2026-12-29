# Stage 36: finer windows for Sigma(72x3) and Sigma(36x3) (12-28, started)
Aim: b about 6.0 inside the window (now 5.86 and 5.90), same rules as stage 29 (loops up to six links, no auxiliary variables, rectangle linear and >= 0). `stage36/run.sh`, `p36_a_desk.jobs`.
1. Ordered states under the present actions at the top of their windows (s = 1.10, 1.08 of FINAL): the known 4^4 and 3^4 states, and new ones by cooling. `scripts/comp_build.py` collects their loop averages.
2. The Sigma(36x3) action used unchanged for Sigma(72x3), hot and ordered starts.
3. `scripts/loop_opt.py` from the top of the present windows: chi22 -> .27, chi23 -> .215 (b = 6.0 is .266, .212) while the gap to the closest ordered state grows by .5 per step. ASSUMED gaps at the start: .1 for the known state (it is balanced slightly above that strength), .5 for cooled ones. LO_CMIN = .22.
Then the strict checks as before.
