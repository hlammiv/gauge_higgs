// STAGE 5: Wilson loops W(R,T), R<=T<=3 (up to 4), canonical, for orbit-locked SU(2) -> 2T and for pure 2T (kappa = inf). L^4, serial.
//   su2_loops <kappa|inf> <L> <beta> <cold|hot> [therm=1000] [meas=5000] [seed=1] [every=5]
// Two versions: 'full' uses the links U; 'proj' uses the nearest 2T element of each unitary-gauge link (gauge invariant: built from U and phi).
// Prints 40 bin averages per loop: '<full|proj> R T b1 ... b40'.
// GRP=2T|2O|2I (environment) selects the subgroup; default 2T.
#include "orbit/orbit_su2.hpp"
#include "orbit/xoshiro.hpp"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
using namespace gh; using namespace gh::orbit;
int main(int c, char** v) {
  if (c < 5) { std::fprintf(stderr, "usage: %s kappa|inf L beta cold|hot [therm meas seed every]\n", v[0]); return 1; }
  const bool pure = !strcmp(v[1], "inf"); const double kap = pure ? 0 : atof(v[1]), beta = atof(v[3]); const int L = atoi(v[2]);
  const int th = c > 5 ? atoi(v[5]) : 1000, ms = c > 6 ? atoi(v[6]) : 5000; Xo R(c > 7 ? strtoull(v[7], 0, 10) : 1); const int ev = c > 8 ? atoi(v[8]) : 5;
  const char* gn = std::getenv("GRP"); const Group grp = parse_group(gn ? gn : "2T"); const Hop hop(grp); const std::vector<Quat> H = group_elements(grp); const int nh = H.size();
  Lattice<4> lat({L, L, L, L}); const std::int64_t V = lat.vol; std::vector<Quat> U(4*V), P(4*V);
  if (!strcmp(v[4], "hot")) for (auto& u : U) u = H[std::min(nh-1, int(R()*nh))];
  auto F = [&](std::int64_t s, int m) { return lat.neighbor_fwd(s, m); }; auto B = [&](std::int64_t s, int m) { return lat.neighbor_bwd(s, m); };
  double w = 0.3; long na = 0, nt = 0; std::vector<double> cum(nh);
  auto lk = [&](std::int64_t s, int m) -> Quat& { return U[4*s+m]; };
  auto sweep = [&] { for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) {
      Quat S{0,0,0,0}; const std::int64_t f = F(s, m);
      for (int n = 0; n < 4; ++n) if (n != m) { const std::int64_t d = B(s, n), fd = B(f, n);
        S = S + lk(f,n) * dag(lk(F(s,n),m)) * dag(lk(s,n)) + dag(lk(fd,n)) * dag(lk(d,m)) * lk(d,n); }
      Quat u = lk(s, m);
      if (!pure) { double e = beta*(u*S).w + 2*kap*hop(u);
        for (int k = 0; k < 4; ++k) { const Quat x = unit({1.0, w*(2*R()-1), w*(2*R()-1), w*(2*R()-1)}) * u; const double en = beta*(x*S).w + 2*kap*hop(x); ++nt;
          if (en >= e || R() < std::exp(en - e)) { u = x; e = en; ++na; } } }
      const Quat X = u*S; const double mx = beta*norm(X); double tot = 0;
      for (int i = 0; i < nh; ++i) { tot += std::exp(beta*(H[i].w*X.w - H[i].x*X.x - H[i].y*X.y - H[i].z*X.z) - mx); cum[i] = tot; }
      const double r = R()*tot; int i = 0; while (i + 1 < nh && cum[i] < r) ++i;
      lk(s, m) = unit(H[i]*u); } };
  constexpr int M = 4; std::vector<Quat> ln[M+1];
  auto loops = [&](const std::vector<Quat>& u, double* out) {          // out[(R-1)*M+(T-1)], R<=T, averaged over planes and orientations
    ln[1] = u; for (int r = 2; r <= M; ++r) { ln[r].resize(4*V); for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) { std::int64_t t = s; for (int k = 1; k < r; ++k) t = F(t, m); ln[r][4*s+m] = ln[r-1][4*s+m]*u[4*t+m]; } }
    for (int r = 1; r <= M; ++r) for (int q = r; q <= M; ++q) { double t = 0;
      for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) { std::int64_t a = s; for (int k = 0; k < r; ++k) a = F(a, m);
        for (int n = 0; n < 4; ++n) if (n != m) { std::int64_t b = s; for (int k = 0; k < q; ++k) b = F(b, n); t += (ln[r][4*s+m]*ln[q][4*a+n]*dag(ln[r][4*b+m])*dag(ln[q][4*s+n])).w; } }
      out[(r-1)*M+q-1] = t/(12.0*V); } };
  for (int t = 0; t < th; ++t) { na = nt = 0; sweep(); if (!pure) w = std::min(2.0, std::max(0.01, w*(na > 0.5*nt ? 1.03 : 0.97))); }
  constexpr int NB = 40; std::vector<double> bf(NB*M*M, 0.0), bp(NB*M*M, 0.0), nn(NB, 0.0); double o[M*M]; const auto t0 = std::chrono::steady_clock::now();
  for (int t = 0; t < ms; ++t) { sweep(); if (t % ev) continue; const int b = std::int64_t(t)*NB/ms; ++nn[b];
    loops(U, o); for (int i = 0; i < M*M; ++i) bf[b*M*M+i] += o[i];
    if (!pure) { for (std::int64_t l = 0; l < 4*V; ++l) { double best = -9; for (const Quat& h : H) { const double d = h.w*U[l].w + h.x*U[l].x + h.y*U[l].y + h.z*U[l].z; if (d > best) { best = d; P[l] = h; } } }
      loops(P, o); for (int i = 0; i < M*M; ++i) bp[b*M*M+i] += o[i]; } }
  const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  std::printf("# su2_loops grp=%s kappa=%s L=%d beta=%.6f start=%s therm=%d meas=%d seed=%s every=%d ms/sweep=%.2f\n", gn ? gn : "2T", v[1], L, beta, v[4], th, ms, c > 7 ? v[7] : "1", ev, 1e3*sec/ms);
  for (int k = 0; k < (pure ? 1 : 2); ++k) for (int r = 1; r <= M; ++r) for (int q = r; q <= M; ++q) { std::printf("%s %d %d", k ? "proj" : "full", r, q);
    for (int b = 0; b < NB; ++b) std::printf(" %.8f", (k ? bp : bf)[b*M*M+(r-1)*M+q-1]/nn[b]);
    std::printf("\n"); }
}
