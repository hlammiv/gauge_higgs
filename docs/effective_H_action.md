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
Not done: simulating S_eff itself. Wilson loops need their own O(1/kappa) correction (perimeter factor and insertions).
