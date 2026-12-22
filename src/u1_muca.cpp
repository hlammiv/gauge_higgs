// MULTICANONICAL beta_c locator for frozen U(1)+charge-q Higgs in unitary gauge. Second, independent check of u1_mixed.
//   ln rho(A) at fixed kappa, A = sum_p (1-cos theta_p), on an L^4 torus: Wang-Landau (then 1/t) builds g(A);
//   g is then FROZEN and a production run gives ln rho = g + ln H. Two-phase analysis at beta: rho(A) exp(-beta A).
//   Hypercubic lattice, full tunnelling, equal WEIGHT: shares neither estimator nor geometry with u1_mixed.
//   u1_muca <q> <L> <kappa> <wl_sweeps> <prod_sweeps> <seed> [elo=0.10] [ehi=0.70] [nbin=240]
// Output: '# trips N' (full traversals between the outer fifths of the range), then 'e lnrho H'.
#include "core/geometry.hpp"
#include "measure/observables.hpp"
#include <chrono>
#include <complex>
#include <cstdio>
#include <cstdlib>
using namespace gh; using C = std::complex<double>;
struct Xo { std::uint64_t s[4]; explicit Xo(std::uint64_t k) { for (auto& v : s) v = k = splitmix64(k + 0x9E3779B97F4A7C15ULL); }
  static std::uint64_t r(std::uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
  double operator()() { const std::uint64_t o = r(s[1]*5, 7)*9, t = s[1] << 17; s[2]^=s[0]; s[3]^=s[1]; s[1]^=s[2]; s[0]^=s[3]; s[2]^=t; s[3]=r(s[3],45);
    return ((o >> 11) + 0.5) / 9007199254740992.0; } };
inline C cpow(C z, int q) { C r = 1; while (q-- > 0) r *= z; return r; }
int main(int c, char** v) {
  if (c < 7) { std::fprintf(stderr, "usage: %s q L kappa wl_sweeps prod_sweeps seed [elo ehi nbin]\n", v[0]); return 1; }
  const int q = atoi(v[1]), L = atoi(v[2]); const double kap = atof(v[3]); const long wl = atol(v[4]), pr = atol(v[5]); Xo R(strtoull(v[6], 0, 10));
  const double elo = c > 7 ? atof(v[7]) : 0.10, ehi = c > 8 ? atof(v[8]) : 0.70; const int nb = c > 9 ? atoi(v[9]) : 240;
  Lattice<4> lat({L, L, L, L}); const std::int64_t V = lat.vol; const double Np = double(lat.n_plaq()), lo = elo*Np, hi = ehi*Np, bw = (hi-lo)/nb;
  std::vector<C> U(4*V, 1.0); std::vector<double> g(nb, 0.0), H(nb, 0.0);
  for (int b = 0; b < nb; ++b) g[b] = 0.7*b*bw;                        // starting slope only; WL replaces it
  auto lk = [&](std::int64_t s, int m) -> C& { return U[4*s+m]; };
  auto F = [&](std::int64_t s, int m) { return lat.neighbor_fwd(s, m); }; auto B = [&](std::int64_t s, int m) { return lat.neighbor_bwd(s, m); };
  auto totA = [&] { double t = 0; for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) for (int n = m+1; n < 4; ++n)
    t += 1 - (lk(s,m) * lk(F(s,m),n) * std::conj(lk(F(s,n),m) * lk(s,n))).real(); return t; };
  std::vector<C> zq; for (int k = 0; k < q; ++k) zq.push_back(std::polar(1.0, 2*kPi*k/q));
  double A = totA(), w = 0.5, lnf = 0; long na = 0, nt = 0; bool inside = false; double b0 = 0.7;
  auto bin = [&](double a) { return std::min(nb-1, std::max(0, int((a-lo)/bw))); };
  // piecewise-linear g through bin centres (slope is beta-like, so it matters inside a bin)
  auto G = [&](double a) { const double x = (a-lo)/bw - 0.5; const int i = std::min(nb-2, std::max(0, int(std::floor(x)))); return g[i] + (x-i)*(g[i+1]-g[i]); };
  auto sweep = [&] {
    for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) {
      C S = 0; const std::int64_t f = F(s, m);
      for (int n = 0; n < 4; ++n) if (n != m) { const std::int64_t d = B(s, n), fd = B(f, n);
        S += lk(f,n) * std::conj(lk(F(s,n),m) * lk(s,n)) + std::conj(lk(fd,n) * lk(d,m)) * lk(d,n); }
      C u = lk(s, m); double p = (u*S).real(), h = cpow(u, q).real();
      auto tryit = [&](C x, bool jump) { const double np = (x*S).real(), nh = jump ? h : cpow(x, q).real(), An = A + p - np;
        double dW;
        if (!inside) dW = b0*(An - A) - 2*kap*(nh - h);                // walk in from the cold start, steering b0
        else { if (An < lo || An >= hi) return false; dW = G(An) - G(A) - 2*kap*(nh - h); }
        if (dW <= 0 || R() < std::exp(-dW)) { u = x; p = np; h = nh; A = An; return true; } return false; };
      for (int k = 0; k < 2; ++k) { const double d = w * (2*R() - 1), t = std::tan(d/2), z = 1/(1+t*t); na += tryit(u * C((1-t*t)*z, 2*t*z), false); ++nt; }
      if (q > 1) tryit(u * zq[1 + int(R() * (q - 1))], true);
      lk(s, m) = u / std::abs(u);
      if (inside) { const int b = bin(A); if (lnf > 0) g[b] += lnf; H[b] += 1; }
    } };
  for (int t = 0; t < 2000 || !(A > lo + bw && A < hi - bw); ++t) { na = nt = 0; sweep(); w = std::min(3.0, std::max(0.02, w * (na > 0.5*nt ? 1.03 : 0.97))); A = totA();
    if (A < lo + 2*bw) b0 -= 0.0005; else if (A > hi - 2*bw) b0 += 0.0005;
    if (t > 20000) { std::printf("# FAILED to enter range e=%.3f\n", A/Np); return 2; } }
  inside = true; const auto t0 = std::chrono::steady_clock::now();
  double f = 0.02; long ups = 0, stages = 0; bool onet = false; const double upsw = 4.0*V;
  for (long t = 1; t <= wl; ++t) { lnf = f; sweep(); ups += long(upsw); if (t % 200 == 0) A = totA();
    if (!onet) { if (t % 100 == 0) { double mn = 1e300, av = 0; for (double x : H) { mn = std::min(mn, x); av += x/nb; }
        if (mn > 0.7*av) { f *= 0.5; ++stages; std::fill(H.begin(), H.end(), 0.0); } }
      if (stages > 0 && f < 20.0*nb/ups) { onet = true; std::fprintf(stderr, "1/t from sweep %ld after %ld halvings\n", t, stages); } }
    else f = 20.0*nb/ups; }
  lnf = 0; std::fill(H.begin(), H.end(), 0.0); long trips = 0; int side = 0;
  for (long t = 1; t <= pr; ++t) { sweep(); if (t % 200 == 0) A = totA();
    const double x = (A-lo)/(hi-lo); if (x < 0.2) { if (side == 1) ++trips; side = -1; } else if (x > 0.8) { if (side == -1) ++trips; side = 1; } }
  const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  std::printf("# u1_muca q=%d L=%d kappa=%g seed=%s wl=%ld prod=%ld onet=%d lnf_end=%.2e ms/sweep=%.3f\n# trips %ld\n", q, L, kap, v[6], wl, pr, int(onet), f, 1e3*sec/(wl+pr), trips);
  for (int b = 0; b < nb; ++b) std::printf("%.6f %.6f %.0f\n", (lo+(b+0.5)*bw)/Np, H[b] > 0 ? g[b]+std::log(H[b]) : -1e30, H[b]);
}
