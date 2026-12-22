// beta = infinity limit of the orbit-locked model: links are pure gauge, U = g_x g_y^dag, leaving the spin model
//   S = -2 kappa sum_<xy> phi_x.phi_y,   phi_x = D(g_x) phi_0 on the orbit SU(2)/H, H = 2T (spin 3) or, with GRP=2I, 2I (spin 6)   (L^4, periodic; flat holonomies are not summed)
// The confined/frozen line of the gauge model must end here, at the ordering transition kappa_c.
//   orbit_spin <L> <k1,k2,...> <cold|hot> [therm=500] [meas=2000] [seed=1]
#include "orbit/spin3.hpp"
#include "orbit/spin6.hpp"
#include <cstring>
#include "orbit/xoshiro.hpp"
#include "measure/observables.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <sstream>
using namespace gh; using namespace gh::orbit;
struct M3 { using F = S3; static constexpr int n = 10; F phi0{}; M3() { phi0[9] = 1/std::sqrt(6.0); } F rot(const Quat& g, const F& f) const { return act(g, f); } };
struct M6 { using F = S6; static constexpr int n = 13; Spin6 S; F phi0 = S.ico; F rot(const Quat& g, const F& f) const { return S.act(g, f); } };
template <class Mod> int run(int c, char** v) {
  if (c < 4) { std::fprintf(stderr, "usage: %s L k1,k2,.. cold|hot|slab [therm meas seed]\n", v[0]); return 1; }
  const int L = atoi(v[1]), th = c > 4 ? atoi(v[4]) : 500, ms = c > 5 ? atoi(v[5]) : 2000; Xo R(c > 6 ? strtoull(v[6], 0, 10) : 1);
  Lattice<4> lat({L, L, L, L}); const std::int64_t V = lat.vol; const Mod md; using Fl = typename Mod::F; constexpr int n10 = Mod::n; std::vector<Fl> f(V, md.phi0);
  auto haar = [&] { return gh::orbit::unit(Quat{R.gauss(), R.gauss(), R.gauss(), R.gauss()}); };
  if (v[3][0] == 'h') for (auto& x : f) x = md.rot(haar(), md.phi0);
  if (v[3][0] == 's') for (std::int64_t i = 0; i < V/2; ++i) f[i] = md.rot(haar(), md.phi0);   // slab: half disordered, half ordered
  std::printf("# orbit_spin L=%d start=%s therm=%d meas=%d\n# kappa E=<phi.phi'> err tau | |M| err | Binder U4=<M^4>/<M^2>^2 | chi_E chi_M | acc ms/sweep\n", L, v[3], th, ms);
  std::stringstream ss(v[2]); std::string tok; double w = 0.5;
  while (std::getline(ss, tok, ',')) { const double k2 = 2*std::stod(tok); long na = 0, nt = 0;
    auto sweep = [&] { for (std::int64_t s = 0; s < V; ++s) { Fl J{}; for (int m = 0; m < 4; ++m) { const Fl &p = f[lat.neighbor_fwd(s,m)], &q = f[lat.neighbor_bwd(s,m)]; for (int j = 0; j < n10; ++j) J[j] += p[j] + q[j]; }
        double e = k2*dot(f[s], J); for (int h = 0; h < 5; ++h) { const Fl x = md.rot(h == 4 ? haar() : gh::orbit::unit(Quat{1.0, w*(2*R()-1), w*(2*R()-1), w*(2*R()-1)}), f[s]); const double en = k2*dot(x, J);
          const bool ok = en >= e || R() < std::exp(en - e); if (h < 4) { ++nt; na += ok; } if (ok) { f[s] = x; e = en; } }
        const double n = 1/std::sqrt(dot(f[s], f[s])); for (double& x : f[s]) x *= n; } };
    for (int t = 0; t < th; ++t) { na = nt = 0; sweep(); w = std::min(3.0, std::max(0.02, w*(na > 0.5*nt ? 1.03 : 0.97))); }
    Stats E, M; double m2 = 0, m4 = 0; const auto t0 = std::chrono::steady_clock::now(); na = nt = 0;
    for (int t = 0; t < ms; ++t) { sweep(); double e = 0; Fl a{}; for (std::int64_t s = 0; s < V; ++s) { for (int m = 0; m < 4; ++m) e += dot(f[s], f[lat.neighbor_fwd(s,m)]); for (int j = 0; j < n10; ++j) a[j] += f[s][j]/V; }
      const double q = dot(a, a); E.add(e/(4*V)); M.add(std::sqrt(q)); m2 += q/ms; m4 += q*q/ms; }
    std::printf("%.5f  %.6f %.1e %.1f  %.5f %.1e  %.4f  %.3f %.3f  %.2f %.3f\n", k2/2, E.mean(), E.tau_error(), E.tau_int(), M.mean(), M.tau_error(), m4/(m2*m2), E.susceptibility(4.0*V), M.susceptibility(double(V)), double(na)/nt,
                1e3*std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count()/ms); std::fflush(stdout); }
  return 0;
}
int main(int c, char** v) { const char* g = std::getenv("GRP"); return g && !std::strcmp(g, "2I") ? run<M6>(c, v) : run<M3>(c, v); }
