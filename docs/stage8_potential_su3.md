# Sigma(1080) with a real (6,0) potential: choice and code (2026-12-22)
**Potential:** V(phi) = Tr rho_3^2 - 1/10 with phi read as a symmetric state of six triplets and rho_3 its three-body density matrix (10x10). One quartic term, U(1)_Phi symmetric, and a positive
combination of the paper's channels (1,1), (2,2), (3,3). V >= 0, and V = 0 at the Sigma(1080) singlet. **300 of 300 descents from random phi reach V = 0, all on the Sigma(1080) orbit** (numerical, not a
proof of uniqueness). Other shapes: Sigma(72x3) .025, x^3y^3+cyc .040, (xyz)^2 .120, (x^2+y^2+z^2)^3 .139, x^6 .9; random average .094.
**Code:** `src/orbit/sextic.hpp`, `src/orbit_pot_su3.cpp`; S has + r kappa sum V. Because V is numerically small, r is much larger than for 2T: r kappa of about 2000 holds phi near the orbit (r = 100 at kappa = 20).
**Tests:** action identities 1e-15; kappa/28 law at small kappa; SU(3) plaquette at kappa = 0; jumps on/off at kappa=2, r=1000, beta=4: plaquette .7, hopping .1, V .4 sigma.
The first version failed that test (V 2.9 sigma): the decision to try a jump depended on where a gauge-fixing search got stuck, hence on history. Now it depends on V(phi_x) only and the search restarts.
**Not in the locked model:** the global U(1)_Phi phase. It should not change the kappa -> inf limit, but shifts beta_c at finite kappa; this has to be measured or removed before comparing at finite kappa.
**Locator (plan):** d(F_ord - F_dis)/dr = -kappa (<V>_ord - <V>_dis), so beta_c(r) follows from the locked beta_c by integrating the difference of <V> between the phases.
**To do before production:** speed (about .5 ms per site and sweep now), the U(1)_Phi question, then the r and kappa values, fixed in writing.
