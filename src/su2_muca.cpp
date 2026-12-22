// MULTICANONICAL beta_c locator for orbit-locked SU(2) -> 2T (or pure 2T). Second method, independent of orbit_mixed; as u1_muca.cpp.
//   ln rho(A) at fixed kappa on L^4, A = sum_p (1 - 1/2 Tr U_p): Wang-Landau, then 1/t, then g FROZEN and a production run.
//   Links: 4 Metropolis hits with weight exp(-g(A)), then an exact heatbath over U -> hU, h in 2T, with that same weight.
//   su2_muca <kappa|inf> <L> <wl_sweeps> <prod_sweeps> <seed> [elo=0] [ehi=0.75] [nbin=240]
// Output: '# trips N' (full traversals between the outer fifths), then 'e lnrho H'. Analysis: scripts/muca_analyze.py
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
  if (c < 6) { std::fprintf(stderr, "usage: %s kappa|inf L wl_sweeps prod_sweeps seed [elo ehi nbin]\n", v[0]); return 1; }
  const bool pure = !strcmp(v[1], "inf"); const double kap = pure ? 0 : atof(v[1]); const int L = atoi(v[2]); const long wl = atol(v[3]), pr = atol(v[4]);
  Xo R(strtoull(v[5], 0, 10)); const double elo = c > 6 ? atof(v[6]) : 0.0, ehi = c > 7 ? atof(v[7]) : 0.75; const int nb = c > 8 ? atoi(v[8]) : 240;
  const char* gn = std::getenv("GRP"); const Group grp = parse_group(gn ? gn : "2T"); const Hop hop(grp); const std::vector<Quat> H = group_elements(grp); const int nh = H.size();
  Lattice<4> lat({L, L, L, L}); const std::int64_t V = lat.vol; const double Np = double(lat.n_plaq()), lo = elo*Np - 0.25, hi = ehi*Np + 0.25, bw = (hi-lo)/nb;
  std::vector<Quat> U(4*V); std::vector<double> g(nb), Hi(nb, 0.0), cum(nh), An(nh);
  for (int b = 0; b < nb; ++b) g[b] = 2.0*b*bw;                        // starting slope only; WL replaces it
  auto lk = [&](std::int64_t s, int m) -> Quat& { return U[4*s+m]; };
  auto F = [&](std::int64_t s, int m) { return lat.neighbor_fwd(s, m); }; auto B = [&](std::int64_t s, int m) { return lat.neighbor_bwd(s, m); };
  auto totA = [&] { double t = 0; for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) for (int n = m+1; n < 4; ++n)
    t += 1 - (lk(s,m) * lk(F(s,m),n) * dag(lk(F(s,n),m)) * dag(lk(s,n))).w;
    return t; };
  double A = totA(), w = 0.3, lnf = 0, b0 = 2.0; long na = 0, nt = 0; bool inside = false;
  auto bin = [&](double a) { return std::min(nb-1, std::max(0, int((a-lo)/bw))); };
  auto G = [&](double a) { if (!inside) return b0*a; if (a < lo || a >= hi) return 1e300;
    const double x = (a-lo)/bw - 0.5; const int i = std::min(nb-2, std::max(0, int(std::floor(x)))); return g[i] + (x-i)*(g[i+1]-g[i]); };
  auto sweep = [&] {
    for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) {
      Quat S{0,0,0,0}; const std::int64_t f = F(s, m);
      for (int n = 0; n < 4; ++n) if (n != m) { const std::int64_t d = B(s, n), fd = B(f, n);
        S = S + lk(f,n) * dag(lk(F(s,n),m)) * dag(lk(s,n)) + dag(lk(fd,n)) * dag(lk(d,m)) * lk(d,n); }
      Quat u = lk(s, m); double p = (u*S).w;
      if (!pure) { double h = hop(u), gA = G(A);
        for (int k = 0; k < 4; ++k) {
          const Quat x = unit({1.0, w*(2*R()-1), w*(2*R()-1), w*(2*R()-1)}) * u; const double np = (x*S).w, xh = hop(x), gn = G(A + p - np);
          const double dW = gn - gA - 2*kap*(xh - h); ++nt;
          if (dW <= 0 || R() < std::exp(-dW)) { A += p - np; u = x; p = np; h = xh; gA = gn; ++na; } } }
      const Quat X = u*S; double mn = 1e300, tot = 0;
      for (int i = 0; i < nh; ++i) { An[i] = A + p - (H[i].w*X.w - H[i].x*X.x - H[i].y*X.y - H[i].z*X.z); cum[i] = G(An[i]); mn = std::min(mn, cum[i]); }
      for (int i = 0; i < nh; ++i) { tot += std::exp(mn - cum[i]); cum[i] = tot; }
      const double r = R()*tot; int i = 0; while (i + 1 < nh && cum[i] < r) ++i;
      A = An[i]; lk(s, m) = unit(H[i]*u);
      if (inside) { const int b = bin(A); if (lnf > 0) g[b] += lnf; Hi[b] += 1; }
    } };
  for (int t = 0; t < 1000 || !(A > lo + bw && A < hi - bw); ++t) { na = nt = 0; sweep(); if (!pure) w = std::min(2.0, std::max(0.01, w*(na > 0.5*nt ? 1.03 : 0.97))); A = totA();
    if (A < lo + 2*bw) b0 -= 0.002; else if (A > hi - 2*bw) b0 += 0.002;
    if (t > 50000) { std::printf("# FAILED to enter range e=%.3f\n", A/Np); return 2; } }
  inside = true; const auto t0 = std::chrono::steady_clock::now();
  double f = 0.02; long stages = 0; double ups = 0; bool onet = false;
  for (long t = 1; t <= wl; ++t) { lnf = f; sweep(); ups += 4.0*V; if (t % 200 == 0) A = totA();
    if (!onet) { if (t % 100 == 0) { double mn = 1e300, av = 0; for (double x : Hi) { mn = std::min(mn, x); av += x/nb; }
        if (mn > 0.7*av) { f *= 0.5; ++stages; std::fill(Hi.begin(), Hi.end(), 0.0); } }
      if (stages > 0 && f < 20.0*nb/ups) { onet = true; std::fprintf(stderr, "1/t from sweep %ld after %ld halvings\n", t, stages); } }
    else f = 20.0*nb/ups; }
  lnf = 0; std::fill(Hi.begin(), Hi.end(), 0.0); long trips = 0; int side = 0; double xmin = 9, xmax = -9;
  for (long t = 1; t <= pr; ++t) { sweep(); if (t % 200 == 0) A = totA();
    const double x = (A-lo)/(hi-lo); xmin = std::min(xmin, x); xmax = std::max(xmax, x); if (x < 0.2) { if (side == 1) ++trips; side = -1; } else if (x > 0.8) { if (side == -1) ++trips; side = 1; } }
  const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  std::printf("# su2_muca q=%s L=%d kappa=%s seed=%s wl=%ld prod=%ld onet=%d lnf_end=%.2e ms/sweep=%.3f reach=%.3f-%.3f\n# trips %ld\n", gn ? gn : "2T", L, v[1], v[5], wl, pr, int(onet), f, 1e3*sec/(wl+pr), xmin, xmax, trips);
  for (int b = 0; b < nb; ++b) std::printf("%.6f %.6f %.0f\n", (lo+(b+0.5)*bw)/Np, Hi[b] > 0 ? g[b]+std::log(Hi[b]) : -1e30, Hi[b]);
}
