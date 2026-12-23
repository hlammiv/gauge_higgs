// beta = infinity limit of the orbit-locked SU(3) model: U = g_x^dag g_y, leaving the spin model S = -2 kappa sum_<xy> W(g_x^dag g_y) on SU(3)/H (L^4, periodic).
// Any group of orbit/orbit_su3.hpp. The confined/frozen line ends at its ordering transition kappa_c. Output: E = <W> per link, which tells the phases apart when the transition is first order.
//   orbit_spin_su3 <S108|S216|S648|S1080> <L> <k1,k2,...> <cold|hot|slab> [therm=500] [meas=1000] [seed=1]
#include "orbit/orbit_su3.hpp"
#include "measure/observables.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <sstream>
using namespace gh; using namespace gh::su3;
int main(int c, char** v) {
  if (c < 5) { std::fprintf(stderr, "usage: %s group L k1,k2,... cold|hot|slab [therm meas seed]\n", v[0]); return 1; }
  const Orbit3 O(v[1]); const int L = atoi(v[2]), th = c > 5 ? atoi(v[5]) : 500, ms = c > 6 ? atoi(v[6]) : 1000; Xo R(c > 7 ? strtoull(v[7], 0, 10) : 1);
  Lattice<4> lat({L, L, L, L}); const std::int64_t V = lat.vol; std::vector<M3> g(V, one());
  for (std::int64_t s = 0; s < V; ++s) if (!strcmp(v[4], "hot") || (!strcmp(v[4], "slab") && s/(V/L) < L/2)) g[s] = haar(R);
  double w = 0.4; long na = 0, nt = 0; std::printf("# %s L=%d start=%s therm=%d meas=%d\n# kappa E err tau | acc ms/sweep\n", v[1], L, v[4], th, ms); std::stringstream ks(v[3]); std::string tk;
  while (std::getline(ks, tk, ',')) { const double k = atof(tk.c_str());
    auto sweep = [&] { for (std::int64_t s = 0; s < V; ++s) { M3 nb[8]; for (int m = 0; m < 4; ++m) { nb[2*m] = g[lat.neighbor_fwd(s, m)]; nb[2*m+1] = g[lat.neighbor_bwd(s, m)]; }
        auto en = [&](const M3& x) { double e = 0; const M3 d = dag(x); for (const M3& n : nb) e += O.hop(d*n); return e; }; double e = en(g[s]);
        for (int h = 0; h < 4; ++h) { const M3 x = h == 3 ? haar(R) : reunit(small(R, w)*g[s]); const double f = en(x), d = 2*k*(f - e); const bool a = d >= 0 || R() < std::exp(d); if (h < 3) { ++nt; na += a; } if (a) { g[s] = x; e = f; } } } };
    for (int t = 0; t < th; ++t) { na = nt = 0; sweep(); w = std::min(3.0, std::max(0.01, w*(na > 0.5*nt ? 1.03 : 0.97))); }
    Stats E; na = nt = 0; const auto t0 = std::chrono::steady_clock::now();
    for (int t = 0; t < ms; ++t) { sweep(); double e = 0; for (std::int64_t s = 0; s < V; ++s) { const M3 d = dag(g[s]); for (int m = 0; m < 4; ++m) e += O.hop(d*g[lat.neighbor_fwd(s, m)]); } E.add(e/(4*V)); }
    std::printf("%.5f  %.6f %.1e %.1f  %.2f %.2f\n", k, E.mean(), E.tau_error(), E.tau_int(), double(na)/nt, 1e3*std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()/ms); std::fflush(stdout);
    if (std::getenv("OS_PROF")) { std::printf("# slices"); for (int x = 0; x < L; ++x) { double e = 0; for (std::int64_t s = x*(V/L); s < (x+1)*(V/L); ++s) { const M3 d = dag(g[s]); for (int m = 0; m < 3; ++m) e += O.hop(d*g[lat.neighbor_fwd(s, m)]); } std::printf(" %.2f", e/(3.0*V/L)); } std::printf("\n"); } }   // energy inside each slice, last configuration
}
