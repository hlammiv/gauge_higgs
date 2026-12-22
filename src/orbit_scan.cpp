// Orbit-locked SU(2) -> 2T/2O/2I: chained ramp in beta OR kappa, with Polyakov loops (phase-diagram completion at small kappa).
//   orbit_scan <2T|2O|2I> <L> <beta|kappa> <fixed value of the other> <v1,v2,...> <cold|hot> [therm=500] [meas=2000] [seed=1]
// |P| = mean over the 4 directions of |spatial average of 1/2 Tr(line)|. Small in the confined phase (~ 1/sqrt(L^3) noise), O(1) in the deconfined 2T phase.
// Caution: at large beta the confined side is a tiny physical box and |P| is large there too; use it only where L is larger than the confinement scale.
#include "orbit/orbit_su2.hpp"
#include "measure/observables.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <sstream>
using namespace gh; using namespace gh::orbit;
int main(int c, char** v) {
  if (c < 7) { std::fprintf(stderr, "usage: %s 2T|2O|2I L beta|kappa fixed v1,v2,.. cold|hot [therm meas seed]\n", v[0]); return 1; }
  const int L = atoi(v[2]), th = c > 7 ? atoi(v[7]) : 500, ms = c > 8 ? atoi(v[8]) : 2000; const std::string ax = v[3]; if (ax != "beta" && ax != "kappa") return 1;
  OrbitGauge g(L, parse_group(v[1]), c > 9 ? strtoull(v[9], 0, 10) : 1); (ax == "beta" ? g.kappa : g.beta) = atof(v[4]); if (v[6][0] == 'h') g.hot(); else g.cold();
  std::printf("# orbit_scan %s L=%d ramp=%s fixed=%s start=%s therm=%d meas=%d\n# beta kappa  plaq err tau chi_p  W err chi_W  |P| err  ms/sweep\n", v[1], L, v[3], v[4], v[6], th, ms);
  std::stringstream ss(v[5]); std::string tok; const std::int64_t V = g.lat.vol;
  while (std::getline(ss, tok, ',')) { (ax == "beta" ? g.beta : g.kappa) = std::stod(tok); for (int t = 0; t < th; ++t) { g.sweep(); g.tune(); }
    Stats p, w, P; const auto t0 = std::chrono::steady_clock::now();
    for (int t = 0; t < ms; ++t) { g.sweep(); p.add(g.plaq()); w.add(g.w_link()); if (t % 5) continue;
      double a = 0; for (int m = 0; m < 4; ++m) { double q = 0; for (std::int64_t s = 0; s < V; ++s) { std::int64_t x = s; Quat l; for (int k = 0; k < L; ++k) { l = l*g.link(x, m); x = g.lat.neighbor_fwd(x, m); } q += l.w; } a += std::fabs(q/V)/4; } P.add(a); }
    std::printf("%.5f %.5f  %.6f %.1e %.1f %.4f  %.6f %.1e %.3f  %.5f %.1e  %.2f\n", g.beta, g.kappa, p.mean(), p.tau_error(), p.tau_int(), p.susceptibility(double(g.lat.n_plaq())), w.mean(), w.tau_error(), w.susceptibility(4.0*V), P.mean(), P.tau_error(),
                1e3*std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count()/ms); std::fflush(stdout); }
}
