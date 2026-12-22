#include "check.hpp"
#include "orbit/orbit_su2.hpp"
#include "rep/rep_general.hpp"
#include "action/vacuum_alignment.hpp"
#include "measure/observables.hpp"
#include <random>
using namespace gh; using namespace gh::orbit;
static std::mt19937_64 mt(5);
static Quat rq() { std::normal_distribution<> n; return unit({n(mt), n(mt), n(mt), n(mt)}); }
int main() {
  const Group gs[3] = {Group::T, Group::O, Group::I}; const int row[3] = {6, 8, 12}; const std::size_t ord[3] = {24, 48, 120};
  for (int i = 0; i < 3; ++i) {
    Hop W(gs[i]); auto H = group_elements(gs[i]); CHECK(H.size() == ord[i], "group order");
    GeneralRep<2> rep({row[i]}, GeneralRep<2>::RealType::Complex);
    const DVec v = singlet_vev<2>(rep, close_group<2>(i == 0 ? gens_2T() : i == 1 ? gens_2O() : gens_2I())).vev;
    double e1 = 0, e2 = 0, e3 = 0;
    for (int t = 0; t < 20; ++t) { const Quat q = rq();
      for (auto& h : H) e1 = std::max({e1, std::fabs(W(h*q) - W(q)), std::fabs(W(q*h) - W(q))});
      e2 = std::max(e2, std::fabs(W(q) - dot(v, rep.rotate(to_mat(q), v)).real()));
      const Quat p = rq(); const Cmat<2> A = to_mat(q*p), B = to_mat(q)*to_mat(p);
      for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b) e3 = std::max(e3, std::abs(A(a,b) - B(a,b))); }
    CHECK_CLOSE(e1, 0, 1e-9, "W(hU)=W(Uh)=W(U)"); CHECK_CLOSE(e2, 0, 1e-7, "W = phi0^dag D(U) phi0"); CHECK_CLOSE(e3, 0, 1e-12, "quaternion product");
  }
  // beta=0: <W> equals the one-link Haar integral (independent sampling), including a barrier-separated kappa
  for (double k : {0.5, 2.0}) {
    OrbitGauge g(4, Group::T, 11); g.kappa = k; g.hot(); Stats w;
    for (int t = 0; t < 100; ++t) { g.sweep(); g.tune(); }
    for (int t = 0; t < 400; ++t) { g.sweep(); w.add(g.w_link()); }
    double a = 0, b = 0; for (int t = 0; t < 1000000; ++t) { const double x = g.hop(rq()), e = std::exp(2*k*(x-1)); a += x*e; b += e; }
    CHECK_CLOSE(w.mean(), a / b, 5 * w.tau_error() + 4e-3, "beta=0 <W> = one-link integral");
  }
  { OrbitGauge g(4, Group::T, 12); g.kappa = 80; g.cold(); Stats w;      // equipartition: 12 quadratic modes/site
    for (int t = 0; t < 200; ++t) { g.sweep(); g.tune(); } for (int t = 0; t < 400; ++t) { g.sweep(); w.add(g.w_link()); }
    CHECK_CLOSE(2 * 2 * 80 * 4 * (1 - w.mean()), 12.0, 0.4, "12 modes per site"); }
  { OrbitGauge g(4, Group::T, 13); g.beta = 1.0; g.hot(); Stats p;       // kappa=0: SU(2) strong coupling u + 4u^5
    for (int t = 0; t < 200; ++t) { g.sweep(); g.tune(); } for (int t = 0; t < 1500; ++t) { g.sweep(); p.add(g.plaq()); }
    CHECK_CLOSE(p.mean(), 0.2434, 5 * p.tau_error() + 6e-4, "kappa=0 SU(2) plaquette at beta=1");
    double worst = 0; for (auto& q : g.U) worst = std::max(worst, std::fabs(norm(q) - 1)); CHECK_CLOSE(worst, 0, 1e-12, "unitarity"); }
  return report("orbit_su2");
}
