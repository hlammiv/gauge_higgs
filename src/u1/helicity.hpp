#pragma once
// Helicity modulus (de Forcrand-Vettorazzo, hep-lat/0311006) for compact U(1): the gauge-sector response to
// a uniform plaquette twist phi imposed in one plane orientation,  Upsilon = (1/V) d^2 F/dphi^2 |_{phi=0}.
// Twisting theta_P -> theta_P + phi for all plaquettes of orientation (mu,nu) in the action beta*sum(1-cos),
// fluctuation-dissipation gives, per plane p=(mu<nu):
//
//     Upsilon_p = (1/V) [ beta * <C_p>  -  beta^2 * Var(J_p) ],
//        C_p = sum_x cos(theta_P(x))   (diamagnetic term; = the plaquette sum)
//        J_p = sum_x sin(theta_P(x))   (paramagnetic "current"; <J_p>=0 by symmetry)
//
// PHYSICS (CORRECTED BY DIRECT TEST 2026-06-14 -- read this before reusing):
//   Upsilon = 0 in the CONFINED phase; Upsilon != 0 in BOTH the Coulomb AND the Higgs phase.
//   => Upsilon is a CONFINEMENT order parameter (redundant with sigma_1), NOT a Coulomb-vs-Higgs discriminant.
//   The naive expectation "Higgs photon is massive => Upsilon=0" is WRONG: the Higgs phase is a SUPERCONDUCTOR,
//   whose large magnetic stiffness is exactly what gives the photon its Meissner mass -> Upsilon stays large.
//   Measured (L=8 point, q=2):  Coulomb (b1.5,k0)=1.19 ;  Confined (b0.7,k0)=0.002 ;  Higgs (b0.9,k3)=0.83
//   (the Higgs point is unambiguously massive: pm m_gamma=1.06, R-ratio=1.17). Upsilon/beta is actually LARGER
//   in Higgs than Coulomb -> no monotonic separation. Keep this as a smooth gauge-side cross-check of sigma_1;
//   for Coulomb-vs-Higgs use m_gamma / a nonlocal electric (Fredenhagen-Marcu) order parameter / kappa->inf Z_q.
//
// Plane selection: with dir 0 = time (the pm anisotropic Ls^3 x Lt convention), the SPATIAL planes (mu>=1)
// give the magnetic helicity, clean of the short L_t. On an isotropic L^4 (point mode) all planes are
// equivalent. Accumulate per config; compute Upsilon from the accumulated moments at the end.
#include "u1/u1.hpp"

namespace gh {
namespace u1 {

template <int D>
struct HelicityAccum {
  static constexpr int NP = D * (D - 1) / 2;
  double sC[NP] = {}, sJ[NP] = {}, sJ2[NP] = {};
  bool   spatial[NP] = {};   // true if the plane has no time direction (dir 0)
  long   n = 0;

  HelicityAccum() {
    int p = 0;
    for (int mu = 0; mu < D; ++mu)
      for (int nu = mu + 1; nu < D; ++nu) { spatial[p] = (mu != 0); ++p; }
  }

  // accumulate one configuration: per-plane cos-sum (C) and sin-sum (J)
  void add(const std::vector<Real>& th, const Lattice<D>& lat) {
    int p = 0;
    for (int mu = 0; mu < D; ++mu)
      for (int nu = mu + 1; nu < D; ++nu) {
        double c = 0.0, sn = 0.0;
        #pragma omp parallel for schedule(static) reduction(+:c,sn)
        for (std::int64_t x = 0; x < lat.vol; ++x) {
          const Real a = plaq_angle<D>(th, lat, x, mu, nu);
          c += std::cos(a); sn += std::sin(a);
        }
        sC[p] += c; sJ[p] += sn; sJ2[p] += sn * sn; ++p;
      }
    ++n;
  }

  // Upsilon averaged over the chosen planes. spatial_only=true -> magnetic helicity (the ij planes).
  double upsilon(double beta, std::int64_t vol, bool spatial_only) const {
    if (n == 0) return 0.0;
    double u = 0.0; int np = 0;
    for (int p = 0; p < NP; ++p) {
      if (spatial_only && !spatial[p]) continue;
      const double Cbar = sC[p] / n, Jbar = sJ[p] / n, J2bar = sJ2[p] / n;
      u += (beta * Cbar - beta * beta * (J2bar - Jbar * Jbar)) / static_cast<double>(vol);
      ++np;
    }
    return np ? u / np : 0.0;
  }
};

}  // namespace u1
}  // namespace gh
