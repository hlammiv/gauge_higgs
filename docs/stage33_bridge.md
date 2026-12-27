# Stage 33 (12-26, in progress)
## A. Window of the Sigma(216x3) action above s = 1.2 (`p33_a_lenore.jobs`)
s = 1.25, 1.3, 1.35: the 4^4 and 3^3 crystals carried over from Sigma(36x3) melt in all 12 runs (within 600 sweeps). Half-frozen 6^4 lattices do not move in 8000 sweeps (pinned wall, as at s = 1-1.1): no information.
Frozen state: its exponent per site is -2.63 s, that of the unfrozen state +17.1 s at s = 1.2 (18^3 x 6 runs), and at s = 1 the unfrozen state is better by 28 per site; since d(difference)/ds = <S>_unfrozen + 2.63 > 0, its advantage GROWS with s. Freezing does not limit the window from above. b on 12^4: runs going.
## B. Path from the Higgs theory to the tuned actions
`loopact` with OC_BR=kappa:beta:t (head of src/loopact.cpp): exponent (1-t) beta sum Re Tr P(hM)/N + t S(h) + 2 kappa sum W(M). t = 0: full Higgs theory at finite kappa; t = 1: tuned discrete action (M decoupled). 2O, 2I use the plain action = the Higgs theory at kappa = infinity, nothing to do.
Tests: output without OC_BR bit-identical; t = 0 reproduces the earlier Sigma(36x3) runs (h plaquette .2086(10), .2075 on 12^4) and su2_loops for 2T (U .5741 / .5748, h .5087 / .5088); t = 1 reproduces 2T alone (.6058 / .6061).
Scan `p33_b_*.jobs`: 8^4, hot, beta 5.8 (2T 2.35), kappa 5, 2.5, 3, 3.5, 4 for 2T, 36x3, 72x3, 216x3, 360x3; t = 0, .1, ..., 1.
