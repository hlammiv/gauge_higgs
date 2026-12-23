// Flat-histogram (multicanonical) simulation of a PURE Sigma-group gauge theory, L^4 periodic: second beta_c locator, independent of the free-energy method (no |H| end point, no metastable branches).
//   weight exp(-b0 A - v(A)), A = sum_p (1 - Re Tr U_p/3); v linear between bin centres, found by a 1/t Wang-Landau run, then frozen for the measurement.
// Update: h in H from exp(-b0 A) (exact heatbath), accepted with exp(-(v(A')-v(A))): detailed balance for the frozen weight.
//   h_muca_su3 <group> <L> <b0> <emax> <wl_sweeps> <meas_sweeps> [seed=1] [bin width in A=1]
// Prints 20 blocks: '# block' lines and 'H <block> <A mean of bin> <v> <count>'; round trips between e < elo and e > ehi.
#include "orbit/orbit_su3.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
using namespace gh; using namespace gh::su3;
int main(int c, char** v) {
  if (c < 7) { std::fprintf(stderr, "usage: %s group L b0 emax wl meas [seed binw]\n", v[0]); return 1; }
  const Orbit3 O(v[1]); const int L = atoi(v[2]); const double b0 = atof(v[3]); const long nwl = atol(v[5]), nm = atol(v[6]); Xo R(c > 7 ? strtoull(v[7], 0, 10) : 1); const double bw = c > 8 ? atof(v[8]) : 1;
  Lattice<4> lat({L, L, L, L}); const std::int64_t V = lat.vol; const double Np = double(lat.n_plaq()), Am = atof(v[4])*Np; const int nb = int(Am/bw) + 2; std::vector<double> w(nb+1, 0.0);
  std::vector<M3> U(4*V, one()); std::vector<Orbit3::V8> scr(O.nk/8);
  auto lk = [&](std::int64_t s, int m) -> M3& { return U[4*s+m]; }; auto F = [&](std::int64_t s, int m) { return lat.neighbor_fwd(s, m); }; auto B = [&](std::int64_t s, int m) { return lat.neighbor_bwd(s, m); };
  auto totA = [&] { double t = 0; for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) for (int n = m+1; n < 4; ++n) t += 1 - retr(lk(s,m)*lk(F(s,m),n), dag(lk(s,n)*lk(F(s,n),m)))/3; return t; };
  auto val = [&](double A) { const double x = std::max(0.0, A/bw - 0.5); const int i = std::min(nb-1, int(x)); return w[i] + (w[i+1]-w[i])*(x-i); };   // bin i covers [i, i+1) bw
  double A = 0; std::vector<double> cnt(nb+1), sm(nb+1); double f = 0; bool wl = true; long trips = 0; int side = 0; const double lo = 0.02*Np, hi = 0.68*Np;
  auto sweep = [&] { for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) { M3 S{}; const std::int64_t g = F(s, m);
      for (int n = 0; n < 4; ++n) if (n != m) { const std::int64_t d = B(s, n), fd = B(g, n); add(S, lk(g,n)*dag(lk(s,n)*lk(F(s,n),m))); add(S, dag(lk(d,m)*lk(fd,n))*lk(d,n)); }
      const M3 u = lk(s, m), x = O.elem(O.draw(u*S, b0/3, scr.data(), R))*u; double An = A + (retr(u, S) - retr(x, S))/3; if (An < 1e-9) An = 0;
      if (An < Am) { const double d = val(An) - val(A); if (d <= 0 || R() < std::exp(-d)) { lk(s, m) = reunit(x); A = An; } }
      const int i = std::min(nb, int(A/bw)); if (wl) w[i] += f; else { cnt[i] += 1; sm[i] += A; } }
    if (A < lo) { if (side == 1) ++trips; side = -1; } else if (A > hi) { if (side == -1) ++trips; side = 1; } };
  if (std::getenv("HM_HOT")) for (auto& u : U) u = O.H[std::min(O.H.size()-1, std::size_t(R()*O.H.size()))]; A = totA();
  if (A >= Am) { std::fprintf(stderr, "start above emax\n"); return 1; }
  const auto t0 = std::chrono::steady_clock::now(); const double t1 = nwl/20.0;
  for (long t = 0; t < nwl; ++t) { f = 0.02*std::min(1.0, t1/(t+1)); sweep(); if (t % 200 == 0) A = totA(); if ((t+1) % (nwl/5) == 0) { std::printf("# WL sweep %ld crossings %ld\n", t+1, trips); std::fflush(stdout); } }
  wl = false; trips = 0; side = 0;
  for (int b = 0; b < 20; ++b) { std::fill(cnt.begin(), cnt.end(), 0); std::fill(sm.begin(), sm.end(), 0); const long tr0 = trips; for (long t = 0; t < nm/20; ++t) { sweep(); if (t % 200 == 0) A = totA(); }
    std::printf("# block %d crossings %ld\n", b, trips - tr0); for (int i = 0; i <= nb; ++i) if (cnt[i] > 0) std::printf("H %d %.6f %.8f %.0f\n", b, sm[i]/cnt[i], val(sm[i]/cnt[i]), cnt[i]); std::fflush(stdout); }
  std::printf("# total crossings %ld ms/sweep %.3f\n", trips, 1e3*std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count()/(nwl+nm)); }
