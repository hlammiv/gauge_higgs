// Orbit-locked SU(2)+Higgs -> 2T/2O/2I driver: config-chained beta ramp (see orbit/orbit_su2.hpp).
//   orbit_gauge <2T|2O|2I> <L> <kappa> <b1,b2,...> <cold|hot> [therm=500] [meas=2000] [seed=1]
// OG_TS=<prefix> dumps the plaquette series per beta. Prints ms/sweep.
#include "orbit/orbit_su2.hpp"
#include "measure/observables.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <sstream>
using namespace gh; using namespace gh::orbit;
int main(int argc, char** argv) {
  if (argc < 6) { std::fprintf(stderr, "usage: %s <2T|2O|2I> <L> <kappa> <b1,b2,..> <cold|hot> [therm meas seed]\n", argv[0]); return 1; }
  const int L = std::atoi(argv[2]);
  const int th = argc > 6 ? std::atoi(argv[6]) : 500, ms = argc > 7 ? std::atoi(argv[7]) : 2000;
  OrbitGauge g(L, parse_group(argv[1]), argc > 8 ? std::strtoull(argv[8], nullptr, 10) : 1);
  g.kappa = std::atof(argv[3]);
  const std::string st = argv[5];
  if (st == "hot") g.hot(); else if (st == "cold") g.cold(); else { std::fprintf(stderr, "start must be cold|hot\n"); return 1; }
  std::printf("# orbit_gauge %s L=%d kappa=%.5f start=%s therm=%d meas=%d\n", argv[1], L, g.kappa, st.c_str(), th, ms);
  std::printf("# beta plaq err tau chi_plaq W err acc ms_per_sweep\n");
  std::stringstream ss(argv[4]); std::string tok; const char* pre = std::getenv("OG_TS");
  while (std::getline(ss, tok, ',')) {
    g.beta = std::stod(tok);
    for (int t = 0; t < th; ++t) { g.sweep(); g.tune(); }
    Stats p, w; double sec = 0;
    for (int t = 0; t < ms; ++t) {
      const auto a = std::chrono::steady_clock::now(); g.sweep();
      sec += std::chrono::duration<double>(std::chrono::steady_clock::now() - a).count();
      p.add(g.plaq()); w.add(g.w_link());
    }
    std::printf("%.5f %.6f %.1e %.1f %.4f %.6f %.1e %.2f %.3f\n", g.beta, p.mean(), p.tau_error(), p.tau_int(),
                p.susceptibility(double(g.lat.n_plaq())), w.mean(), w.tau_error(), g.acc, 1e3 * sec / ms);
    std::fflush(stdout);
    if (pre) { char fn[600]; std::snprintf(fn, sizeof fn, "%s_b%.5f.dat", pre, g.beta);
      if (std::FILE* f = std::fopen(fn, "w")) { for (double x : p.x) std::fprintf(f, "%.7f\n", x); std::fclose(f); } }
  }
  return 0;
}
