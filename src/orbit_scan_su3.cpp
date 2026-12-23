// Orbit-locked SU(3) -> Sigma groups: chained ramp in beta OR kappa with Polyakov loops; SU(3) version of orbit_scan.cpp (same arguments and columns).
//   orbit_scan_su3 <S108|S216|S648|S1080> <L> <beta|kappa> <fixed value of the other> <v1,v2,...> <cold|hot> [therm=500] [meas=2000] [seed=1]
// kappa must be > 0 and finite: no pure-group runs here. |P| = mean over directions of |spatial average of Tr(line)/3|; at large beta it is large on the confined side too (small physical box).
#include "orbit/orbit_su3.hpp"
#include "measure/observables.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <sstream>
using namespace gh; using namespace gh::su3;
int main(int c, char** v) {
  if (c < 7) { std::fprintf(stderr, "usage: %s group L beta|kappa fixed v1,v2,.. cold|hot [therm meas seed]\n", v[0]); return 1; }
  const Orbit3 O(v[1]); const int L = atoi(v[2]), th = c > 7 ? atoi(v[7]) : 500, ms = c > 8 ? atoi(v[8]) : 2000; const std::string ax = v[3]; if (ax != "beta" && ax != "kappa") return 1;
  double be = 0, ka = 0; (ax == "beta" ? ka : be) = atof(v[4]); Xo R(c > 9 ? strtoull(v[9], 0, 10) : 1); Lattice<4> lat({L, L, L, L}); const std::int64_t V = lat.vol; const double Np = double(lat.n_plaq());
  std::vector<M3> U(4*V, one()); if (v[6][0] == 'h') for (auto& u : U) u = O.H[std::min(O.H.size()-1, std::size_t(R()*O.H.size()))];
  auto lk = [&](std::int64_t s, int m) -> M3& { return U[4*s+m]; }; auto F = [&](std::int64_t s, int m) { return lat.neighbor_fwd(s, m); }; auto B = [&](std::int64_t s, int m) { return lat.neighbor_bwd(s, m); };
  double w = 0.3; long na = 0, nt = 0; std::vector<Orbit3::V8> scr(O.nk/8);
  auto sweep = [&] { for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) { M3 S{}; const std::int64_t f = F(s, m);
      for (int n = 0; n < 4; ++n) if (n != m) { const std::int64_t d = B(s, n), fd = B(f, n); add(S, lk(f,n)*dag(lk(s,n)*lk(F(s,n),m))); add(S, dag(lk(d,m)*lk(fd,n))*lk(d,n)); }
      M3 u = lk(s, m); double p = retr(u, S)/3, h = O.hop(u);
      for (int k = 0; k < 4; ++k) { const M3 x = small(R, w)*u; const double np = retr(x, S)/3, xh = O.hop(x), dW = be*(p-np) - 2*ka*(xh-h); ++nt; if (dW <= 0 || R() < std::exp(-dW)) { u = x; p = np; h = xh; ++na; } }
      lk(s, m) = reunit(O.elem(O.draw(u*S, be/3, scr.data(), R))*u); } };
  std::printf("# orbit_scan_su3 %s L=%d ramp=%s fixed=%s start=%s therm=%d meas=%d\n# beta kappa  plaq err tau chi_p  W err chi_W  |P| err  ms/sweep\n", v[1], L, v[3], v[4], v[6], th, ms);
  std::stringstream ss(v[5]); std::string tok; while (std::getline(ss, tok, ',')) { (ax == "beta" ? be : ka) = std::stod(tok); if (!(ka > 0) || ka > 1e4) { std::fprintf(stderr, "kappa out of range\n"); return 1; }
    for (int t = 0; t < th; ++t) { na = nt = 0; sweep(); w = std::min(2.0, std::max(0.01, w*(na > .5*nt ? 1.03 : .97))); }
    Stats p, W, P; const auto t0 = std::chrono::steady_clock::now();
    for (int t = 0; t < ms; ++t) { sweep(); double a = 0, k = 0; for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) { k += O.hop(lk(s,m)); for (int n = m+1; n < 4; ++n) a += retr(lk(s,m)*lk(F(s,m),n), dag(lk(s,n)*lk(F(s,n),m)))/3; }
      p.add(a/Np); W.add(k/(4*V)); if (t % 5) continue; double q = 0; for (int m = 0; m < 4; ++m) { C z = 0; for (std::int64_t s = 0; s < V; ++s) { std::int64_t x = s; M3 l = one(); for (int j = 0; j < L; ++j) { l = l*lk(x, m); x = F(x, m); } z += C(l.r[0]+l.r[4]+l.r[8], l.i[0]+l.i[4]+l.i[8]); } q += std::abs(z)/(12.0*V); } P.add(q); }
    std::printf("%.5f %.5f  %.6f %.1e %.1f %.4f  %.6f %.1e %.3f  %.5f %.1e  %.2f\n", be, ka, p.mean(), p.tau_error(), p.tau_int(), p.susceptibility(Np), W.mean(), W.tau_error(), W.susceptibility(4.0*V), P.mean(), P.tau_error(), 1e3*std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count()/ms); std::fflush(stdout); }
}
