// MIXED-PHASE beta_c locator for orbit-locked SU(2) -> 2T/2O/2I (same method as u1_mixed.cpp; model in orbit/orbit_su2.hpp).
//   weight exp(-a A - (A-A0)^2/(2 s^2) + 2 kappa sum_links W(U)),  A = sum_p (1 - 1/2 Tr U_p), A0 = e0 Np, s^2 = 0.05 Np
//   b(e0) = a + <A-A0>/s^2 = <d ln rho/dA>; flat in e0 while a slab exists, plateau = beta_c. beta is never input.
// Serial. Updates per link: 4 local Metropolis hits (full weight), then h in H drawn from exp(-a A) (exact heatbath for
// the linear part) and accepted with the change of the Gaussian term: exact detailed balance.
//   orbit_mixed <2T|2O|2I> <L> <T> <kappa> <e0> <a_init> [therm=4000] [meas=20000] [seed=1]
// OM_PURE=1: links restricted to H (kappa = infinity theory); kappa is ignored, only the H heatbath runs.
// OM_FREE=1: canonical run at beta=a_init (tests). OM_START=cold|hot|slab|gauge (hot = random H elements; gauge = random gauge transform of U = 1: disordered phase without trapped flux at large beta; gslab = that in the first half of T, U = 1 in the other).
// OM_TS=n: every n sweeps (from the start, thermalization included) print sweep, W of each time slice, spatial plaquette of each time slice to stderr.
// OM_SITE=n: n Metropolis rotations of a whole site per sweep (plaquettes unchanged, only W changes): needed at large beta, where single links cannot rotate. First hit of every four is a random group element.
#include "orbit/orbit_su2.hpp"
#include "orbit/vexp.hpp"
#include "measure/observables.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
using namespace gh; using namespace gh::orbit;
struct Xo { std::uint64_t s[4]; explicit Xo(std::uint64_t k) { for (auto& v : s) v = k = splitmix64(k + 0x9E3779B97F4A7C15ULL); }
  static std::uint64_t r(std::uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
  double operator()() { const std::uint64_t o = r(s[1]*5, 7)*9, t = s[1] << 17; s[2]^=s[0]; s[3]^=s[1]; s[1]^=s[2]; s[0]^=s[3]; s[2]^=t; s[3]=r(s[3],45);
    return ((o >> 11) + 0.5) / 9007199254740992.0; } };
int main(int c, char** v) {
  if (c < 7) { std::fprintf(stderr, "usage: %s 2T|2O|2I L T kappa e0 a_init [therm meas seed]\n", v[0]); return 1; }
  const Group grp = parse_group(v[1]); const Hop hop(grp); const std::vector<Quat> H = group_elements(grp); const int nh = H.size();
  const int L = atoi(v[2]), T = atoi(v[3]); const double kap = atof(v[4]), e0 = atof(v[5]); double a = atof(v[6]);
  const int th = c > 7 ? atoi(v[7]) : 4000, ms = c > 8 ? atoi(v[8]) : 20000; Xo R(c > 9 ? strtoull(v[9], 0, 10) : 1);
  const bool fre = std::getenv("OM_FREE"), pure = std::getenv("OM_PURE"); const char* st = std::getenv("OM_START"); if (!st) st = fre ? "cold" : "slab";
  Lattice<4> lat({L, L, L, T}); const std::int64_t V = lat.vol; const double Np = double(lat.n_plaq()), A0 = e0*Np;
  std::vector<Quat> U(4*V);
  for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m)
    if (!strcmp(st, "hot") || (!strcmp(st, "slab") && s/(V/T) < T/2)) U[4*s+m] = H[std::min(nh-1, int(R()*nh))];
  if (!strcmp(st, "gauge") || !strcmp(st, "gslab")) { std::vector<Quat> g(V); for (std::int64_t s = 0; s < (st[1] == 's' ? V/T*(T/2) : V); ++s) { Quat& x = g[s]; double n; do { x = Quat{2*R()-1, 2*R()-1, 2*R()-1, 2*R()-1}; n = norm(x); } while (n > 1 || n < 1e-3); x = unit(x); }
    for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) U[4*s+m] = dag(g[s])*g[lat.neighbor_fwd(s, m)]; }
  auto lk = [&](std::int64_t s, int m) -> Quat& { return U[4*s+m]; };
  auto F = [&](std::int64_t s, int m) { return lat.neighbor_fwd(s, m); }; auto B = [&](std::int64_t s, int m) { return lat.neighbor_bwd(s, m); };
  auto totA = [&] { double t = 0; for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) for (int n = m+1; n < 4; ++n)
    t += 1 - (lk(s,m) * lk(F(s,m),n) * dag(lk(F(s,n),m)) * dag(lk(s,n))).w; return t; };
  double A = totA(), w = 0.3; const double is2 = fre ? 0.0 : 1.0/(0.05*Np); long na = 0, nt = 0; std::vector<double> cum(nh); std::array<std::vector<double>, 4> Hs; for (const Quat& h : H) { Hs[0].push_back(h.w); Hs[1].push_back(h.x); Hs[2].push_back(h.y); Hs[3].push_back(h.z); }
  const int nsite = std::getenv("OM_SITE") && !pure ? atoi(std::getenv("OM_SITE")) : 0; double ws = 0.3; long ma_ = 0, ms_ = 0;
  auto sweep = [&] {
    for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) {
      Quat S{0,0,0,0}; const std::int64_t f = F(s, m);
      for (int n = 0; n < 4; ++n) if (n != m) { const std::int64_t d = B(s, n), fd = B(f, n);
        S = S + lk(f,n) * dag(lk(F(s,n),m)) * dag(lk(s,n)) + dag(lk(fd,n)) * dag(lk(d,m)) * lk(d,n); }
      Quat u = lk(s, m); double p = (u*S).w, h = hop(u);
      for (int k = 0; k < (pure ? 0 : 4); ++k) {
        const Quat x = unit({1.0, w*(2*R()-1), w*(2*R()-1), w*(2*R()-1)}) * u; const double np = (x*S).w, xh = hop(x), dA = p - np;
        const double dW = a*dA + is2*dA*(A - A0 + 0.5*dA) - 2*kap*(xh - h); ++nt;
        if (dW <= 0 || R() < std::exp(-dW)) { u = x; p = np; h = xh; A += dA; ++na; } }
      const Quat X = u*S; const double mx = std::fabs(a)*norm(X); double tot = 0; double* __restrict e = cum.data();
      const double *hw = Hs[0].data(), *hx = Hs[1].data(), *hy = Hs[2].data(), *hz = Hs[3].data();
      #pragma omp simd
      for (int i = 0; i < nh; ++i) e[i] = vexp(a*(hw[i]*X.w - hx[i]*X.x - hy[i]*X.y - hz[i]*X.z) - mx);
      for (int i = 0; i < nh; ++i) { tot += e[i]; e[i] = tot; }
      const double r = R()*tot; int i = 0; while (i + 1 < nh && cum[i] < r) ++i;
      const Quat x = H[i]*u; const double dA = p - (x*S).w, dW = is2*dA*(A - A0 + 0.5*dA);
      if (dW <= 0 || R() < std::exp(-dW)) { u = x; A += dA; }
      lk(s, m) = unit(u);
    }
    for (std::int64_t s = 0; nsite && s < V; ++s) { std::int64_t b[4]; double h = 0; for (int m = 0; m < 4; ++m) { b[m] = B(s, m); h += hop(lk(s,m)) + hop(lk(b[m],m)); }
      for (int k = 0; k < nsite; ++k) { Quat g; if (k % 4 == 0) { double n; do { g = Quat{2*R()-1, 2*R()-1, 2*R()-1, 2*R()-1}; n = norm(g); } while (n > 1 || n < 1e-3); g = unit(g); } else g = unit({1.0, ws*(2*R()-1), ws*(2*R()-1), ws*(2*R()-1)});
        Quat o[4], i[4]; double x = 0; for (int m = 0; m < 4; ++m) { o[m] = unit(g*lk(s,m)); i[m] = unit(lk(b[m],m)*dag(g)); x += hop(o[m]) + hop(i[m]); }
        const bool ok = x >= h || R() < std::exp(2*kap*(x - h)); if (k % 4) { ++ms_; if (ok) ++ma_; }
        if (ok) { h = x; for (int m = 0; m < 4; ++m) { lk(s,m) = o[m]; lk(b[m],m) = i[m]; } } } }
  };
  const int ts = std::getenv("OM_TS") ? atoi(std::getenv("OM_TS")) : 0;
  auto prt = [&](int t) { if (!ts || t % ts) return; std::fprintf(stderr, "%d", t); for (int j = 0; j < T; ++j) { double k = 0; for (std::int64_t i = 4*V/T*j; i < 4*V/T*(j+1); ++i) k += hop(U[i]); std::fprintf(stderr, " %.4f", k/(4*V/T)); }
    for (int j = 0; j < T; ++j) { double k = 0; for (std::int64_t s = V/T*j; s < V/T*(j+1); ++s) for (int m = 0; m < 3; ++m) for (int n = m+1; n < 3; ++n) k += (lk(s,m) * lk(F(s,m),n) * dag(lk(F(s,n),m)) * dag(lk(s,n))).w; std::fprintf(stderr, " %.5f", k/(3.0*V/T)); } std::fprintf(stderr, "\n"); };
  double run = 0; int nr = 0;
  for (int t = 0; t < th; ++t) { na = nt = ma_ = ms_ = 0; sweep(); prt(t+1); if (nsite) ws = std::min(2.0, std::max(0.01, ws*(ma_ > 0.5*ms_ ? 1.03 : 0.97))); w = std::min(2.0, std::max(0.01, w*(na > 0.5*nt ? 1.03 : 0.97))); A = totA();
    if (!fre && t < th*4/5) { run += A - A0; if (++nr == 50) { a += 0.5*is2*run/nr; run = 0; nr = 0; } } }
  Stats sA, sP, sW; std::vector<double> prof(T, 0.0); const auto t0 = std::chrono::steady_clock::now();
  const int wev = std::getenv("OM_WEV") ? atoi(std::getenv("OM_WEV")) : 50;   // sweeps between W and slice measurements
  for (int t = 0; t < ms; ++t) { sweep(); prt(th+t+1); if (t % 100 == 0) A = totA(); sA.add(a + is2*(A - A0)); sP.add(1 - A/Np);
    if (t % wev == 0) { double k = 0; for (auto& u : U) k += hop(u); sW.add(k/(4*V));
      for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 3; ++m) for (int n = m+1; n < 3; ++n)
        prof[s/(V/T)] += (lk(s,m) * lk(F(s,m),n) * dag(lk(F(s,n),m)) * dag(lk(s,n))).w; } }
  const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); double lo = 9, hi = -9;
  for (double x : prof) { x /= (3.0*V/T)*((ms + wev - 1)/wev); lo = std::min(lo, x); hi = std::max(hi, x); }
  std::printf("# grp L T kappa e0 | b(e0) err tau | plaq perr | slice_min slice_max | ms/sweep | W werr\n");
  std::printf("%s %d %d %.4f %.4f  %.5f %.5f %.1f  %.5f %.5f  %.3f %.3f  %.2f  %.10f %.10f\n", v[1], L, T, pure ? 1e9 : kap, e0, sA.mean(), sA.tau_error(), sA.tau_int(),
              sP.mean(), sP.tau_error(), lo, hi, 1e3*sec/ms, sW.mean(), sW.tau_error());
}
