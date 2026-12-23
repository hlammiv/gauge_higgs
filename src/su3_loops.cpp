// WILSON LOOPS (R,T <= 4) in the orbit-locked SU(3)+Higgs model and in plain SU(3). Same output format as su2_loops.cpp ("full" lines, 40 bins).
//   su3_loops <S108|S216|S648|S1080|SU3> <kappa> <L> <beta> <cold|hot> [therm=500] [meas=2000] [seed=1] [every=5]
// SU3 ignores kappa (= 0) and adds 3 overrelaxation sweeps per Metropolis sweep. hot = random elements of H (group) or Haar (SU3).
// No pure-H mode on purpose: kappa <= 0 or > 1e4 is refused for a group.
#include "orbit/orbit_su3.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
using namespace gh; using namespace gh::su3;
static void overrelax(M3& u, const M3& S) {   // microcanonical reflection in the three SU(2) subgroups; keeps Re Tr(u S)
  for (int k = 0; k < 3; ++k) { const int x = k == 2 ? 1 : 0, y = k == 0 ? 1 : 2; const M3 X = u*S;
    double a0 = X.r[4*x] + X.r[4*y], a3 = X.i[4*x] - X.i[4*y], a2 = X.r[3*x+y] - X.r[3*y+x], a1 = X.i[3*x+y] + X.i[3*y+x]; const double n = a0*a0 + a1*a1 + a2*a2 + a3*a3; if (n < 1e-20) continue;
    // g = (V^dag)^2 with V the unit quaternion of the block: Re Tr(g V) = Re Tr(V)
    const double i = 1/std::sqrt(n); a0 *= i; a1 *= -i; a2 *= -i; a3 *= -i; const double b0 = 2*a0*a0 - 1, b1 = 2*a0*a1, b2 = 2*a0*a2, b3 = 2*a0*a3;
    M3 g = one(); g.r[4*x] = g.r[4*y] = b0; g.i[4*x] = b3; g.i[4*y] = -b3; g.r[3*x+y] = b2; g.i[3*x+y] = b1; g.r[3*y+x] = -b2; g.i[3*y+x] = b1; u = g*u; } }
int main(int c, char** v) {
  if (c < 6) { std::fprintf(stderr, "usage: %s S108|S216|S648|S1080|SU3 kappa L beta cold|hot [therm meas seed every]\n", v[0]); return 1; }
  const bool plain = !strcmp(v[1], "SU3"); const double kap = plain ? 0 : atof(v[2]), beta = atof(v[4]); const int L = atoi(v[3]);
  if (!plain && !(kap > 0 && kap <= 1e4)) { std::fprintf(stderr, "kappa must be in (0, 1e4]\n"); return 1; }
  const int th = c > 6 ? atoi(v[6]) : 500, ms = c > 7 ? atoi(v[7]) : 2000, ev = c > 9 ? atoi(v[9]) : 5; Xo R(c > 8 ? strtoull(v[8], 0, 10) : 1);
  std::unique_ptr<Orbit3> O; if (!plain) O = std::make_unique<Orbit3>(v[1]); std::vector<Orbit3::V8> scr(plain ? 0 : O->nk/8);
  constexpr int NB = 40, M = 4; if (ms/ev < NB || L < 2*M) { std::fprintf(stderr, "need meas/every >= 40 and L >= 8\n"); return 1; }
  Lattice<4> lat({L, L, L, L}); const std::int64_t V = lat.vol; std::vector<M3> U(4*V, one());
  if (!strcmp(v[5], "hot")) for (auto& u : U) u = plain ? haar(R) : O->H[std::min(O->H.size()-1, std::size_t(R()*O->H.size()))];
  std::vector<int> fw(4*V), bw(4*V); for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) { fw[4*s+m] = lat.neighbor_fwd(s, m); bw[4*s+m] = lat.neighbor_bwd(s, m); }
  auto lk = [&](int s, int m) -> M3& { return U[4*s+m]; }; auto F = [&](int s, int m) { return fw[4*s+m]; }; auto B = [&](int s, int m) { return bw[4*s+m]; };
  auto staple = [&](int s, int m) { M3 S{}; const int f = F(s, m); for (int n = 0; n < 4; ++n) if (n != m) { const int d = B(s, n), fd = B(f, n);
    add(S, lk(f,n)*dag(lk(s,n)*lk(F(s,n),m))); add(S, dag(lk(d,m)*lk(fd,n))*lk(d,n)); } return S; };
  double w = 0.3; long na = 0, nt = 0; const double b3 = beta/3;
  auto sweep = [&] {
    for (int s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) { const M3 S = staple(s, m); M3 u = lk(s, m); double p = retr(u, S), h = plain ? 0 : O->hop(u);
      for (int k = 0; k < 4; ++k) { const M3 x = small(R, w)*u; const double np = retr(x, S), xh = plain ? 0 : O->hop(x), d = b3*(np - p) + 2*kap*(xh - h); ++nt; if (d >= 0 || R() < std::exp(d)) { u = x; p = np; h = xh; ++na; } }
      if (!plain) u = O->elem(O->draw(u*S, b3, scr.data(), R))*u;
      lk(s, m) = reunit(u); }
    if (plain) for (int r = 0; r < 3; ++r) for (int s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) { M3 u = lk(s, m); overrelax(u, staple(s, m)); lk(s, m) = reunit(u); } };
  std::vector<M3> ln[M+1]; double o[M*M];
  auto loops = [&] { ln[1] = U; for (int r = 2; r <= M; ++r) { ln[r].resize(4*V); for (int s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) ln[r][4*s+m] = U[4*s+m]*ln[r-1][4*F(s, m)+m]; }
    for (int r = 1; r <= M; ++r) for (int q = r; q <= M; ++q) { double t = 0; for (int s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) { int a = s; for (int k = 0; k < r; ++k) a = F(a, m);
        for (int n = (r == q ? m+1 : 0); n < 4; ++n) if (n != m) { int b = s; for (int k = 0; k < q; ++k) b = F(b, n); t += retr(ln[r][4*s+m]*ln[q][4*a+n], dag(ln[q][4*s+n]*ln[r][4*b+m])); } }
      o[(r-1)*M+q-1] = t/((r == q ? 18.0 : 36.0)*V); } };
  for (int t = 0; t < th; ++t) { na = nt = 0; sweep(); w = std::min(2.0, std::max(0.01, w*(na > 0.5*nt ? 1.03 : 0.97))); }
  std::vector<double> bf(NB*M*M, 0.0), nn(NB, 0.0); const auto t0 = std::chrono::steady_clock::now();
  for (int t = 0; t < ms; ++t) { sweep(); if (t % ev) continue; const int b = std::int64_t(t)*NB/ms; ++nn[b]; loops(); for (int i = 0; i < M*M; ++i) bf[b*M*M+i] += o[i]; }
  const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  std::printf("# su3_loops grp=%s kappa=%g L=%d beta=%.6f start=%s therm=%d meas=%d seed=%s every=%d ms/sweep=%.2f\n", v[1], kap, L, beta, v[5], th, ms, c > 8 ? v[8] : "1", ev, 1e3*sec/ms);
  for (int r = 1; r <= M; ++r) for (int q = r; q <= M; ++q) { std::printf("full %d %d", r, q); for (int b = 0; b < NB; ++b) std::printf(" %.8f", bf[b*M*M+(r-1)*M+q-1]/nn[b]); std::printf("\n"); }
}
