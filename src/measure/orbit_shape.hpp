#pragma once
// Gauge-invariant Higgs ORBIT-SHAPE probe: which gauge orbit (hence which stabilizer) does phi sit on?
// V_c[psi] = <M, P_c M>, M = psi psi^dag, |psi|=1, is constant on gauge orbits. psi is phi smeared
// covariantly n times,  psi_x <- normalize(psi_x + sum_mu [D(U)psi_{x+mu} + D(U)^dag psi_{x-mu}]),
// which removes O(1/kappa) site noise but leaves an aligned condensate fixed for ANY residual gauge
// texture (residual links stabilize phi_0). For SU(2) spin-3, channel C2=6 (J=2):
//   V_2 = 0 on the 2T orbit;  4/21 = 0.1905 on the m=0 orbit (stabilizer U(1)).
#include "action/scalar_invariants.hpp"
#include "core/scalar_field.hpp"
#include "core/fields.hpp"
#include <cmath>
#include <vector>

namespace gh {

template <int D, int N>
struct OrbitShape {
  const CasimirChannels<N>& ch;
  std::vector<Complex> Q;   // value superoperator of the single requested channel

  OrbitShape(const CasimirChannels<N>& c, Real casimir) : ch(c) {
    std::vector<Real> f(c.n_channels(), 0.0);
    int hit = -1;
    for (int i = 0; i < c.n_channels(); ++i) if (std::fabs(c.lambda[i] - casimir) < 1e-3) hit = i;
    if (hit < 0) throw std::runtime_error("OrbitShape: no channel with that Casimir");
    f[hit] = 1.0;
    Q = c.build_value_superop(f);
  }
  Real site(const DVec& psi) const { return ch.value_cached(psi, Q, 0.0); }

  static void normalize(DVec& v) {
    const Real n = std::sqrt(v.norm2());
    for (int k = 0; k < v.size(); ++k) v(k) *= Complex(1.0 / n, 0);
  }
  // Volume average of V_c after n covariant smearing steps.
  Real measure(const CVecField<D>& phi, const GaugeField<D, N>& U, const Representation<N>& rep, int n) const {
    const Lattice<D>& lat = *phi.lat;
    CVecField<D> a = phi, b = phi;
    for (int it = 0; it < n; ++it) {
      #pragma omp parallel for schedule(static)
      for (std::int64_t s = 0; s < lat.vol; ++s) {
        DVec v = a.get(s);
        for (int mu = 0; mu < D; ++mu) {
          const std::int64_t f = lat.neighbor_fwd(s, mu), w = lat.neighbor_bwd(s, mu);
          const DVec vf = rep.rotate(U(s, mu), a.get(f)), vb = rep.rotate_dag(U(w, mu), a.get(w));
          for (int k = 0; k < v.size(); ++k) v(k) += vf(k) + vb(k);
        }
        normalize(v);
        b.set(s, v);
      }
      std::swap(a.data, b.data);
    }
    Real tot = 0.0;
    #pragma omp parallel for schedule(static) reduction(+:tot)
    for (std::int64_t s = 0; s < lat.vol; ++s) { DVec v = a.get(s); normalize(v); tot += site(v); }
    return tot / static_cast<Real>(lat.vol);
  }
};

}  // namespace gh
