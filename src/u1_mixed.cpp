// MIXED-PHASE beta_c locator for frozen U(1)+charge-q Higgs in unitary gauge (links only):
//   S = beta A - 2 kappa sum_links cos(q theta),   A = sum_p (1 - cos theta_p).
// beta is never input. A is held near A0 = e0*Np, between the two phases, by the weight
//   exp(-a A - (A-A0)^2/(2 s^2) + 2 kappa sum cos q theta);  integrating d/dA of it to zero gives exactly
//   b(e0) := <d ln rho/dA> = a + <A-A0>/s^2.
// On an elongated L^3 x T lattice the phases form a slab; b(e0) is then FLAT in e0 (interface area constant)
// and the plateau equals beta_c. No tunnelling needed. The plateau test is over e0, not over any target value.
//   u1_mixed <q> <L> <T> <kappa> <e0> <a_init> [therm=2000] [meas=10000] [seed=1]
// U1M_FREE=1: ordinary canonical run at beta=a_init (tests); U1M_START=cold|hot|slab (default slab).
#include "core/geometry.hpp"
#include "measure/observables.hpp"
#include <chrono>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
using namespace gh; using C = std::complex<double>;
struct Xo { std::uint64_t s[4]; explicit Xo(std::uint64_t k) { for (auto& v : s) v = k = splitmix64(k + 0x9E3779B97F4A7C15ULL); }
  static std::uint64_t r(std::uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
  double operator()() { const std::uint64_t o = r(s[1]*5, 7)*9, t = s[1] << 17; s[2]^=s[0]; s[3]^=s[1]; s[1]^=s[2]; s[0]^=s[3]; s[2]^=t; s[3]=r(s[3],45);
    return ((o >> 11) + 0.5) / 9007199254740992.0; } };
inline C cpow(C z, int q) { C r = 1; while (q-- > 0) r *= z; return r; }
int main(int c, char** v) {
  if (c < 7) { std::fprintf(stderr, "usage: %s q L T kappa e0 a_init [therm meas seed]\n", v[0]); return 1; }
  const int q = atoi(v[1]), L = atoi(v[2]), T = atoi(v[3]); const double kap = atof(v[4]), e0 = atof(v[5]); double a = atof(v[6]);
  const int th = c > 7 ? atoi(v[7]) : 2000, ms = c > 8 ? atoi(v[8]) : 10000; Xo R(c > 9 ? strtoull(v[9], 0, 10) : 1);
  const bool fre = std::getenv("U1M_FREE"); const char* st = std::getenv("U1M_START"); if (!st) st = fre ? "cold" : "slab";
  Lattice<4> lat({L, L, L, T}); const std::int64_t V = lat.vol; const double Np = double(lat.n_plaq()), A0 = e0 * Np;
  std::vector<C> U(4 * V, 1.0);
  for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) {
    const bool hot = !strcmp(st, "hot") || (!strcmp(st, "slab") && s / (V / T) < T / 2);
    if (hot) U[4*s+m] = std::polar(1.0, 2 * kPi * int(R() * q) / q); }
  auto lk = [&](std::int64_t s, int m) -> C& { return U[4*s+m]; };
  auto F = [&](std::int64_t s, int m) { return lat.neighbor_fwd(s, m); }; auto B = [&](std::int64_t s, int m) { return lat.neighbor_bwd(s, m); };
  auto totA = [&] { double t = 0; for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) for (int n = m+1; n < 4; ++n)
    t += 1 - (lk(s,m) * lk(F(s,m),n) * std::conj(lk(F(s,n),m) * lk(s,n))).real(); return t; };
  double A = totA(), w = 0.5; const double is2 = fre ? 0.0 : 1.0 / (0.05 * Np); long na = 0, nt = 0;   // s^2 = 0.05 Np
  std::vector<C> zq; for (int k = 0; k < q; ++k) zq.push_back(std::polar(1.0, 2*kPi*k/q));
  auto sweep = [&] {
    for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) {
      C S = 0; const std::int64_t f = F(s, m);
      for (int n = 0; n < 4; ++n) if (n != m) { const std::int64_t d = B(s, n), fd = B(f, n);
        S += lk(f,n) * std::conj(lk(F(s,n),m) * lk(s,n)) + std::conj(lk(fd,n) * lk(d,m)) * lk(d,n); }
      C u = lk(s, m); double p = (u*S).real(), h = cpow(u, q).real();
      auto tryit = [&](C x, bool jump) { const double np = (x*S).real(), nh = jump ? h : cpow(x, q).real(), dA = p - np;
        const double dW = a*dA + is2 * dA * (A - A0 + 0.5*dA) - 2*kap*(nh - h);
        if (dW <= 0 || R() < std::exp(-dW)) { u = x; p = np; h = nh; A += dA; return true; } return false; };
      for (int k = 0; k < 2; ++k) { const double d = w * (2*R() - 1), t = std::tan(d/2), g = 1/(1+t*t);
        na += tryit(u * C((1-t*t)*g, 2*t*g), false); ++nt; }
      if (q > 1) tryit(u * zq[1 + int(R() * (q - 1))], true);
      lk(s, m) = u / std::abs(u);
    } };
  // thermalization: tune width, re-centre a so that <A>=A0 (a is frozen before measuring)
  double run = 0; int nr = 0;
  for (int t = 0; t < th; ++t) { na = nt = 0; sweep(); w = std::min(3.0, std::max(0.02, w * (na > 0.5*nt ? 1.03 : 0.97))); A = totA();
    if (!fre && t < th*4/5) { run += A - A0; if (++nr == 50) { a += 0.5 * is2 * run / nr; run = 0; nr = 0; } } }
  Stats sA, sP; const auto t0 = std::chrono::steady_clock::now(); std::vector<double> prof(T, 0.0);
  for (int t = 0; t < ms; ++t) { sweep(); if (t % 100 == 0) A = totA(); sA.add(a + is2 * (A - A0)); sP.add(1 - A/Np);
    if (t % 50 == 0) for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 3; ++m) for (int n = m+1; n < 3; ++n)
      prof[s/(V/T)] += (lk(s,m) * lk(F(s,m),n) * std::conj(lk(F(s,n),m) * lk(s,n))).real(); }
  const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); double lo = 9, hi = -9;
  for (double x : prof) { x /= (3.0 * V / T) * ((ms + 49) / 50); lo = std::min(lo, x); hi = std::max(hi, x); }
  std::printf("# q L T kappa e0 | b(e0) err tau | plaq perr | slice_min slice_max | ms/sweep\n");
  std::printf("%d %d %d %.4f %.4f  %.5f %.5f %.1f  %.5f %.5f  %.3f %.3f  %.2f\n", q, L, T, kap, e0, sA.mean(), sA.tau_error(), sA.tau_int(),
              sP.mean(), sP.tau_error(), lo, hi, 1e3*sec/ms);
}
