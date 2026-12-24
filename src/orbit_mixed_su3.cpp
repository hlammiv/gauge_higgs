// MIXED-PHASE beta_c locator for orbit-locked SU(3) -> Sigma groups. Same method, output and options as orbit_mixed.cpp; model in orbit/orbit_su3.hpp.
//   weight exp(-a A - (A-A0)^2/(2 s^2) + 2 kappa sum_links W(U)),  A = sum_p (1 - 1/3 Re Tr U_p), A0 = e0 Np, s^2 = 0.05 Np;  b(e0) = a + <A-A0>/s^2
//   orbit_mixed_su3 <S108|S216|S648|S1080> <L> <T> <kappa> <e0> <a_init> [therm=4000] [meas=20000] [seed=1]
// OM_PURE=1: links restricted to H (kappa = infinity). NOT to be used for Sigma(1080) before the blind Higgs value is committed.
// OM_FREE=1: canonical run at beta=a_init. OM_START=cold|hot|slab|haar|gauge (gauge: random gauge transform of U = 1, the disordered phase without trapped flux, for beta > 15). OM_NOJUMP=1: no H heatbath (test: averages must not change).
#include "orbit/orbit_su3.hpp"
#include "measure/observables.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
using namespace gh; using namespace gh::su3;
int main(int c, char** v) {
  if (c < 7) { std::fprintf(stderr, "usage: %s S108|S216|S648|S1080 L T kappa e0 a_init [therm meas seed]\n", v[0]); return 1; }
  const Orbit3 O(v[1]); const int L = atoi(v[2]), T = atoi(v[3]); const double kap = atof(v[4]), e0 = atof(v[5]); double a = atof(v[6]);
  const int th = c > 7 ? atoi(v[7]) : 4000, ms = c > 8 ? atoi(v[8]) : 20000; Xo R(c > 9 ? strtoull(v[9], 0, 10) : 1);
  const bool fre = std::getenv("OM_FREE"), pure = std::getenv("OM_PURE"), nojump = std::getenv("OM_NOJUMP"); const char* st = std::getenv("OM_START"); if (!st) st = fre ? "cold" : "slab";
  Lattice<4> lat({L, L, L, T}); const std::int64_t V = lat.vol; const double Np = double(lat.n_plaq()), A0 = e0*Np;
  std::vector<M3> U(4*V, one()); auto rh = [&] { return O.H[std::min(O.H.size()-1, std::size_t(R()*O.H.size()))]; };
  for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) { if (!strcmp(st, "haar")) U[4*s+m] = haar(R); else if (!strcmp(st, "hot") || (!strcmp(st, "slab") && s/(V/T) < T/2)) U[4*s+m] = rh(); }
  if (!strcmp(st, "gauge")) { std::vector<M3> g(V); for (auto& x : g) x = haar(R); for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) U[4*s+m] = dag(g[s])*g[lat.neighbor_fwd(s, m)]; }
  auto lk = [&](std::int64_t s, int m) -> M3& { return U[4*s+m]; };
  auto F = [&](std::int64_t s, int m) { return lat.neighbor_fwd(s, m); }; auto B = [&](std::int64_t s, int m) { return lat.neighbor_bwd(s, m); };
  auto plq = [&](std::int64_t s, int m, int n) { return retr(lk(s,m)*lk(F(s,m),n), dag(lk(s,n)*lk(F(s,n),m)))/3; };
  auto totA = [&] { double t = 0; for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) for (int n = m+1; n < 4; ++n) t += 1 - plq(s, m, n); return t; };
  double A = totA(), w = 0.3; const double is2 = fre ? 0.0 : 1.0/(0.05*Np); long na = 0, nt = 0; std::vector<Orbit3::V8> scr(O.nk/8);
  auto sweep = [&] {
    for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) {
      M3 S{}; const std::int64_t f = F(s, m);
      for (int n = 0; n < 4; ++n) if (n != m) { const std::int64_t d = B(s, n), fd = B(f, n); add(S, lk(f,n)*dag(lk(s,n)*lk(F(s,n),m))); add(S, dag(lk(d,m)*lk(fd,n))*lk(d,n)); }
      M3 u = lk(s, m); double p = retr(u, S)/3, h = pure ? 0 : O.hop(u);
      for (int k = 0; k < (pure ? 0 : 4); ++k) {
        const M3 x = small(R, w)*u; const double np = retr(x, S)/3, xh = O.hop(x), dA = p - np, dW = a*dA + is2*dA*(A - A0 + 0.5*dA) - 2*kap*(xh - h); ++nt;
        if (dW <= 0 || R() < std::exp(-dW)) { u = x; p = np; h = xh; A += dA; ++na; } }
      if (!nojump) { const M3 x = O.elem(O.draw(u*S, a/3, scr.data(), R))*u; const double dA = p - retr(x, S)/3, dW = is2*dA*(A - A0 + 0.5*dA);
        if (dW <= 0 || R() < std::exp(-dW)) { u = x; A += dA; } }
      lk(s, m) = reunit(u);
    } };
  double run = 0; int nr = 0;
  for (int t = 0; t < th; ++t) { na = nt = 0; sweep(); w = std::min(2.0, std::max(0.01, w*(na > 0.5*nt ? 1.03 : 0.97))); A = totA();
    if (!fre && t < th*4/5) { run += A - A0; if (++nr == 50) { a += 0.5*is2*run/nr; run = 0; nr = 0; } } }
  Stats sA, sP, sW; std::vector<double> prof(T, 0.0); const auto t0 = std::chrono::steady_clock::now(); const int ev = std::getenv("OM_WEV") ? atoi(std::getenv("OM_WEV")) : 50;   // sweeps between W and slice measurements
  for (int t = 0; t < ms; ++t) { sweep(); if (t % 100 == 0) A = totA(); sA.add(a + is2*(A - A0)); sP.add(1 - A/Np);
    if (t % ev == 0) { double k = 0; for (auto& u : U) k += O.hop(u); sW.add(k/(4*V)); for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 3; ++m) for (int n = m+1; n < 3; ++n) prof[s/(V/T)] += plq(s, m, n); } }
  const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); double lo = 9, hi = -9;
  for (double x : prof) { x /= (3.0*V/T)*((ms + ev - 1)/ev); lo = std::min(lo, x); hi = std::max(hi, x); }
  std::printf("# grp L T kappa e0 | b(e0) err tau | plaq perr | slice_min slice_max | ms/sweep | W werr\n");
  std::printf("%s %d %d %.4f %.4f  %.5f %.5f %.1f  %.5f %.5f  %.3f %.3f  %.2f  %.10f %.10f\n", v[1], L, T, pure ? 1e9 : kap, e0, sA.mean(), sA.tau_error(), sA.tau_int(), sP.mean(), sP.tau_error(), lo, hi, 1e3*sec/ms, sW.mean(), sW.tau_error());
}
