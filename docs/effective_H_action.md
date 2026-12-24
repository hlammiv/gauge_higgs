# Effective discrete-group action at order 1/kappa (2026-12-23)
Completes docs/kappa_coefficient_note.md. U_l = h_l exp(i w.T); W does not depend on h_l, is even in w, and has the same curvature in all directions for the seven groups, so <w_a w_b> = delta_ab dG/(2 kappa C2). To order 1/kappa at fixed beta:

  S_eff[h] = beta (1 - C_F dG/(kappa C2)) sum_p (1 - Re Tr h_p/N) - beta^2 dG/(4 kappa C2) sum_l sum_a [(1/N) Im Tr(T_a h_l Staple_l)]^2   (+ const)

The second term is the square of the traceless antihermitian part of link times staple: products of two plaquettes sharing a link. No free parameter.
Test: first-order prediction c = C_F dG/C2 + beta_H dG/(4 C2) Delta x/Delta a for beta_c = beta_H (1 + c/kappa + ...), from short pure-H runs at beta_H (`scripts/eff_action_slope.py`, stage22/; 6^4 SU(2), 4^4 SU(3), one seed). Fits: quartic, kappa >= 8 and >= 12 (2I: cubic, kappa >= 4 and >= 8).

| H | rescaling of beta | staple^2 term | sum | measured c |
|---|---|---|---|---|
| 2T | .188 | .223 | .411(1) | .401, .406 |
| 2O | .113 | .300 | .412(3) | .397, .439 |
| 2I | .054 | .320 | .374(2) | .395, .376 |
| Sigma(36x3) | 1.333 | .262 | 1.596 | 1.576, 1.590 |
| Sigma(72x3) | .889 | .221 | 1.110 | 1.083, 1.102 |
| Sigma(216x3) | .711 | .248 | .959(1) | .959, .971 |
| Sigma(360x3) | .593 | .245 | .837(1) | .812, .827 |

Measured c has no quoted error; the spread of the two fits is a guide. The c values were known before this calculation, but nothing was adjusted.
Share of the measured shift beta_c(kappa) - beta_H given by c/kappa alone: 2T 86 % at kappa = 8, 94 % at 20; Sigma(360x3) 67 % at 8, 95 % at 40. Lower kappa needs the 1/kappa^2 terms.
No production run of S_eff yet. Wilson loops need their own O(1/kappa) correction (perimeter factor and insertions).

## Simulation code: `src/heff.cpp` (2026-12-23)
Build: `g++ -std=c++20 -O3 -march=native -funroll-loops -fno-trapping-math -fno-math-errno -fopenmp-simd -Isrc src/heff.cpp -o build/heff`. Run: `build/heff 2T 8 12 2.2 hot 400 2000 1` (group, L, kappa or inf, beta, start, warm-up, sweeps, seed). Links are group-element numbers; all products come from tables.
Update: heatbath of the Wilson term, then accept/reject with the change of the staple^2 term. Prints all run parameters, a, x, dS/dbeta, dS/d(1/kappa), Polyakov loop, and the largest mismatch between the running and the recomputed action.
Short checks passed: kappa = inf reproduces a and x of the separate Python code (2T, Sigma(36x3), Sigma(360x3)); heatbath and plain Metropolis updates agree at b2 = .5, .6 (acceptance .46, .78), a stronger term than intended use; running action exact to 1e-11.
Speed, one core at nice 19 on a busy desktop: about 1.3 ms/sweep on 4^4 for 2T/2I at physical couplings or less, 7-10 ms for Sigma(360x3).
**Plan for beta_c:** do NOT integrate in beta to a large beta0: the staple^2 coupling grows as beta^2 and ends up beating the Wilson term. Start from the pure group at fixed beta, where the free energies are known, and integrate dS/d(1/kappa) in 1/kappa.
Not done: beta_c(kappa) with S_eff, finite-size checks, corrected Wilson loops.

## First look at the freezing line of S_eff (2026-12-23, exploratory: 4^4, one seed, coarse grid, no error bars)
`scripts/heff_look.py`, outputs stage22/look_*.txt. Free-energy difference linked through grid points where both phases survive.

| kappa | 2T: S_eff | 2T: full model | Sigma(360x3): S_eff | full model |
|---|---|---|---|---|
| 20 | 2.202 | 2.201 | 4.222 | 4.231 |
| 12 | 2.237 | 2.236 | 4.355 | 4.388 |
| 8 | 2.283 | 2.284 | 4.542 | 4.669 |
| 6 | 2.333 | 2.339 | 4.757 | 5.157 |
| 5 | 2.377 | 2.396 | 4.957 | 5.769 |
| 4 | 2.450 | 2.481 | 5.337 | 7.196 |
| 3.5 | | | 5.811 | 8.536 |

Full-model values between measured kappa (2T: 5) are interpolated in 1/kappa. S_eff is good to 1.3 % for 2T down to kappa = 4; for Sigma(360x3) it is 3 % low at kappa = 8, 14 % at 5, 26 % at 4.
Whether there is scaling just below the line was NOT tested: that needs Creutz ratios. The plaquette of h is not the plaquette of U and cannot be used for it.
