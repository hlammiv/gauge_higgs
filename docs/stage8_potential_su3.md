# Sigma(1080) with a real (6,0) potential: choice and code (2026-12-22)
**Potential:** V(phi) = Tr rho_3^2 - 1/10 with phi read as a symmetric state of six triplets and rho_3 its three-body density matrix (10x10). One quartic term, U(1)_Phi symmetric, and a positive
combination of the paper's channels (1,1), (2,2), (3,3). V >= 0, and V = 0 at the Sigma(1080) singlet. **300 of 300 descents from random phi reach V = 0, all on the Sigma(1080) orbit** (numerical, not a
proof of uniqueness). Other shapes: Sigma(72x3) .025, x^3y^3+cyc .040, (xyz)^2 .120, (x^2+y^2+z^2)^3 .139, x^6 .9; random average .094.
**Code:** `src/orbit/sextic.hpp`, `src/orbit_pot_su3.cpp`; S has + r kappa sum V. Because V is numerically small, r is much larger than for 2T: r kappa of about 2000 holds phi near the orbit (r = 100 at kappa = 20).
**Tests:** action identities 1e-15; kappa/28 law at small kappa; SU(3) plaquette at kappa = 0; jumps on/off at kappa=2, r=1000, beta=4: plaquette .7, hopping .1, V .4 sigma.
The first version failed that test (V 2.9 sigma): the decision to try a jump depended on where a gauge-fixing search got stuck, hence on history. Now it depends on V(phi_x) only and the search restarts.
**The global phase, removed (2026-12-22 evening):** ternary sextics have one cubic SU(3) invariant I3 (73 terms, normalized to 1 at the Sigma(1080) singlet). The potential is now
V + s (1 - Re I3), s = 0.2: it breaks U(1)_Phi to Z3 and gives the phase mode a mass, one of the terms our paper says SU(3) allows. For s = .05 to .6, 300 of 300 descents still end at Sigma(1080). Alone, the cubic
would prefer (x^2+y^2+z^2)^3 (Re I3 = 1.21), so s must stay below about .66. Z3 phases remain, frozen at large kappa.
Limit check at kappa=20, beta=4.2, 3^4, ordered phase (locked model: plaquette .96719(8), hopping .8998(2)):

| r | s=0.2: plaquette, hopping | s=0: plaquette, hopping |
|---|---|---|
| 300 | .96653(13), .8910(3) | .96633(14), .8744(2) |
| 1000 | .96682(14), .8974(2) | .96680(15), .8888(3) |
| 10000 | .96718(14), .8990(2) | .96704(14), .8976(3) |

**Speed:** vectorized kernels (equal to the plain ones to 1e-15, `scripts/test_sextic_fast.cpp`): about .11 ms per site and sweep instead of .56 on the loaded desktop. 10 phi hits per sweep.
Jumps on/off repeated after the rewrite (kappa=2, r=1000, beta=4): s=0: -.4, .8, -.5 sigma; s=.2: .2, -1.2, -.9 sigma (plaquette, hopping, V).
**Locator (plan):** d(F_ord - F_dis)/dr = -kappa (<V>_ord - <V>_dis), so beta_c(r) follows from the locked beta_c by integrating the difference of <V> between the phases.
**To do before production:** r and kappa values and the integration grid in r, fixed in writing.
