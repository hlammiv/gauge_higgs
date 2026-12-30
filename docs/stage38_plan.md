# Stage 38: third glueball point, better Sigma(36x3), Sigma(216x3) with the Sigma(36x3) action (12-29, queued on lenore / loranne behind stage 37)
Third short-distance ratio chi33 = -ln[W33 W22/(W32 W23)], 12^4. Scale from Sigma(72x3) with the new action: b 5.79 .2007(24), 5.95 .1539(25), 6.07 .1385(22), 6.12 .1364(18). Same relation between the three ratios for Sigma(360x3) (b 5.98/5.95/5.96 at s = 1.06, 6.09/6.06/6.11 at 1.1) and Sigma(216x3) (6.00/6.01/6.07 at 1.3): independent support for the windows. Sigma(36x3), present action: s = 1.06 5.96/5.94/5.93, 1.08 5.93/5.89/5.87.
Step 7 of opt_S108C: 6.11/5.93/5.82 (s = 1): not finer at longer distance. Its T_c run is dropped.
Queue on lenore (`stage38/queue_lenore.sh`): (a) `p38_a`: Sigma(216x3) with `stage29/FINAL_S108.txt` and with the Sigma(360x3) action, hot, ordered, coolings; (b) tuning of Sigma(36x3) on 12^4 with 26 replicas, chi22, chi23, chi33 -> .266, .212, .148 (b = 6): D from 1.06 x the present action (rectangle fixed at its value > 0), E from step 5 of opt_S108C (rectangle 0); checks `scripts/battery3.py`; (c) glueballs + tension: Sigma(360x3) 18^4 s = 1.087, Sigma(216x3) 16^4 s = 1.3, 2T 18^4 s = 1.24; loranne: 2O 18^4 2.5, 2I 18^4 2.51.
Not done (as told to the user before): extra weights per trace value. Sigma(36x3) has seven distinct trace values up to conjugation, the five functions plus a constant already span six dimensions, so only one more parameter per shape would be gained.

## Outcome of tunings D and E (12-29, on LQ): both FAIL; Sigma(36x3) keeps its present action (b about 5.90)
Independent hot starts on 12^4 (2000 + 3000 sweeps) do NOT reproduce the ratios seen during the tuning: D step 23 .352/.315 against .270/.211 in the tuning chain, E step 23 .430/.462 against .272/.246. The chains (300 sweeps per step) were not in equilibrium; plaquettes still drift after 5000 sweeps. The ratios read off the tuning log were therefore misleading.
| step, s | b chi22 / chi23 | known 4^4 state at s = 1 |
|---|---|---|
| D3 1 | 5.898(4)/5.876(5) | melts slowly |
| D3 1.06 | 5.952(8)/5.895(9) | |
| D7 1 | 5.884(6)/5.848(7) | stays |
| D11 1 | 5.863(9)/5.832(12) | stays |
| D15-D23 1 | 5.81-5.74 / 5.77-5.71 | stays at a changed plaquette |
| E3 1 | 5.959(18)/5.845(10) | melts slowly |
| E7-E23 1 | 5.78-5.63 / 5.72-5.55 | melts slowly or not within 6000 sweeps |
Going further with s lowers b from D7 / E3 on. All tunings so far (A-E, and P4 unchanged) end at b = 5.85-5.90 with agreeing ratios.

## Third glueball point, part 1 of 2 (12-29, LQ, 20 runs each, C(1)/C(2), GB_SKIP=6; PRELIMINARY)
Sigma(360x3) 18^4 s = 1.087 (1200 sweeps per run, blocks of 60 sweeps, errors may be too small): sqrt(sigma) .1969(30), 0++ 3.53(15), 2++ 5.28(19). Sigma(216x3) 16^4 s = 1.3 (4000 sweeps): .2319(66), 3.77(23), 5.75(35).
Part 2 (glue2) runs since 9:34 pm. loranne: `stage38/queue_loranne2.sh` replaces the old queue.
