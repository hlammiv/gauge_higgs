// Orbit-shape probe: reference values, gauge invariance, smearing fixes an aligned condensate.
#include "check.hpp"
#include "measure/orbit_shape.hpp"
#include "rep/rep_general.hpp"
#include "rep/finite_subgroups.hpp"
#include "action/vacuum_alignment.hpp"
#include <random>
using namespace gh;
int main() {
  GeneralRep<2> rep({6}, GeneralRep<2>::RealType::Complex);
  CasimirChannels<2> ch(rep);
  OrbitShape<4, 2> S(ch, 6.0);
  auto G = close_group<2>(gens_2T());
  DVec v2T = singlet_vev<2>(rep, G).vev;
  CHECK_CLOSE(S.site(v2T), 0.0, 1e-9, "V2(2T orbit)=0");
  // m=0 vector: average of the diagonal U(1) (null vector of T^3)
  DMat P(7, 7); const int n = 64;
  for (int i = 0; i < n; ++i) { Cmat<2> u; const double t = 4 * kPi * i / n;
    u(0,0) = std::polar(1.0, t/2); u(1,1) = std::polar(1.0, -t/2); u(0,1) = u(1,0) = 0; P = P + rep.rep_matrix(u); }
  DVec m0(7); double best = 0;
  for (int j = 0; j < 7; ++j) { DVec e(7); e(j) = Complex(1,0); DVec w = P * e; if (w.norm2() > best) { best = w.norm2(); m0 = w; } }
  OrbitShape<4,2>::normalize(m0);
  CHECK_CLOSE(S.site(m0), 4.0/21.0, 1e-9, "V2(m=0 orbit)=4/21");
  // aligned condensate with residual-group links in a random gauge: smearing leaves V2 unchanged
  Lattice<4> lat({4,4,4,4}); Rng rng(7); std::mt19937 g(3);
  for (int which = 0; which < 2; ++which) {
    const DVec& v0 = which ? m0 : v2T;
    GaugeField<4,2> U(lat), W(lat); W.hot(rng, 3.0); CVecField<4> phi(lat, 7);
    for (std::int64_t s = 0; s < lat.vol; ++s) phi.set(s, rep.rotate(W(s,0), v0));
    for (std::int64_t s = 0; s < lat.vol; ++s) for (int mu = 0; mu < 4; ++mu) {
      Cmat<2> h = Cmat<2>::identity();
      if (which) { const double t = std::uniform_real_distribution<>(0, 2*kPi)(g); h(0,0)=std::polar(1.0,t); h(1,1)=std::polar(1.0,-t); }
      else h = G[g() % G.size()];
      U(s,mu) = W(s,0) * h * W(lat.neighbor_fwd(s,mu),0).dagger();
    }
    CHECK_CLOSE(link_energy<4>(phi, U, rep), 1.0, 1e-9, "aligned: L_link=1");
    CHECK_CLOSE(S.measure(phi, U, rep, 8), which ? 4.0/21.0 : 0.0, 1e-8, "smearing preserves orbit");
  }
  return report("orbit_shape");
}
