// beta = infinity limit of the orbit-locked model: links are pure gauge, U = g_x g_y^dag, leaving the spin model
//   S = -2 kappa sum_<xy> phi_x.phi_y,   phi_x = D(g_x) phi_0 on the orbit SU(2)/H, H = 2T (spin 3) or, with GRP=2I, 2I (spin 6), GRP=2O, 2O (spin 4)   (L^4, periodic; flat holonomies are not summed)
// The confined/frozen line of the gauge model must end here, at the ordering transition kappa_c.
//   orbit_spin <L> <k1,k2,...> <cold|hot> [therm=500] [meas=2000] [seed=1]
#include "orbit/spin3.hpp"
#include "orbit/spin6.hpp"
#include <cstring>
#include "orbit/xoshiro.hpp"
#include "measure/observables.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <sstream>
using namespace gh; using namespace gh::orbit;
struct M3 { using F = S3; static constexpr int n = 10; F phi0{}; M3() { phi0[9] = 1/std::sqrt(6.0); } F rot(const Quat& g, const F& f) const { return act(g, f); } };
struct M6 { using F = S6; static constexpr int n = 13; Spin6 S; F phi0 = S.ico; F rot(const Quat& g, const F& f) const { return S.act(g, f); } };
struct M4 { // spin 4, H = 2O: first 9 entries = sum over the three cube axes of the Schmidt-normalized Y4 (dot = sum of P4), then the axes themselves (carried along, re-orthonormalized)
  using F = std::array<double, 18>; static constexpr int n = 9; F phi0{}; M4() { phi0[9] = phi0[13] = phi0[17] = 1; fill(phi0); }
  static void fill(F& f) { static const double a1 = std::sqrt(10.0)/4, a2 = std::sqrt(5.0)/4, a3 = std::sqrt(70.0)/4, a4 = std::sqrt(35.0)/8, nn = 1/std::sqrt(5.25); for (int j = 0; j < 9; ++j) f[j] = 0;
    for (int a = 0; a < 3; ++a) { const double x = f[9+3*a], y = f[10+3*a], z = f[11+3*a], r = z*z, x2 = x*x-y*y, y2 = 2*x*y; f[0] += nn*(35*r*r-30*r+3)/8; f[1] += nn*a1*z*(7*r-3)*x; f[2] += nn*a1*z*(7*r-3)*y;
      f[3] += nn*a2*(7*r-1)*x2; f[4] += nn*a2*(7*r-1)*y2; f[5] += nn*a3*z*(x*x2-y*y2); f[6] += nn*a3*z*(x*y2+y*x2); f[7] += nn*a4*(x2*x2-y2*y2); f[8] += nn*a4*2*x2*y2; } }
  F rot(const Quat& g, const F& f) const { const Mat3 R = gh::orbit::rot(g); F o; double* e = o.data()+9;
    for (int a = 0; a < 2; ++a) for (int i = 0; i < 3; ++i) e[3*a+i] = R[i][0]*f[9+3*a]+R[i][1]*f[10+3*a]+R[i][2]*f[11+3*a];
    double r = 1/std::sqrt(e[0]*e[0]+e[1]*e[1]+e[2]*e[2]); for (int i = 0; i < 3; ++i) e[i] *= r; const double d = e[0]*e[3]+e[1]*e[4]+e[2]*e[5]; for (int i = 0; i < 3; ++i) e[3+i] -= d*e[i];
    r = 1/std::sqrt(e[3]*e[3]+e[4]*e[4]+e[5]*e[5]); for (int i = 0; i < 3; ++i) e[3+i] *= r; e[6] = e[1]*e[5]-e[2]*e[4]; e[7] = e[2]*e[3]-e[0]*e[5]; e[8] = e[0]*e[4]-e[1]*e[3]; fill(o); return o; } };
inline double dot(const M4::F& a, const M4::F& b) { double t = 0; for (int i = 0; i < 9; ++i) t += a[i]*b[i]; return t; }
template <class Mod> int run(int c, char** v) {
  if (c < 4) { std::fprintf(stderr, "usage: %s L k1,k2,.. cold|hot|slab [therm meas seed]\n", v[0]); return 1; }
  const int L = atoi(v[1]), th = c > 4 ? atoi(v[4]) : 500, ms = c > 5 ? atoi(v[5]) : 2000; Xo R(c > 6 ? strtoull(v[6], 0, 10) : 1);
  Lattice<4> lat({L, L, L, L}); const std::int64_t V = lat.vol; const Mod md; using Fl = typename Mod::F; constexpr int n10 = Mod::n; std::vector<Fl> f(V, md.phi0);
  auto haar = [&] { return gh::orbit::unit(Quat{R.gauss(), R.gauss(), R.gauss(), R.gauss()}); };
  if (v[3][0] == 'h') for (auto& x : f) x = md.rot(haar(), md.phi0);
  if (v[3][0] == 's') for (std::int64_t i = 0; i < V/2; ++i) f[i] = md.rot(haar(), md.phi0);   // slab: half disordered, half ordered
  std::printf("# orbit_spin L=%d start=%s therm=%d meas=%d\n# kappa E=<phi.phi'> err tau | |M| err | Binder U4=<M^4>/<M^2>^2 | chi_E chi_M | acc ms/sweep\n", L, v[3], th, ms);
  std::stringstream ss(v[2]); std::string tok; double w = 0.5;
  while (std::getline(ss, tok, ',')) { const double k2 = 2*std::stod(tok); long na = 0, nt = 0;
    auto sweep = [&] { for (std::int64_t s = 0; s < V; ++s) { Fl J{}; for (int m = 0; m < 4; ++m) { const Fl &p = f[lat.neighbor_fwd(s,m)], &q = f[lat.neighbor_bwd(s,m)]; for (int j = 0; j < n10; ++j) J[j] += p[j] + q[j]; }
        double e = k2*dot(f[s], J); for (int h = 0; h < 5; ++h) { const Fl x = md.rot(h == 4 ? haar() : gh::orbit::unit(Quat{1.0, w*(2*R()-1), w*(2*R()-1), w*(2*R()-1)}), f[s]); const double en = k2*dot(x, J);
          const bool ok = en >= e || R() < std::exp(en - e); if (h < 4) { ++nt; na += ok; } if (ok) { f[s] = x; e = en; } }
        const double n = 1/std::sqrt(dot(f[s], f[s])); for (double& x : f[s]) x *= n; } };
    for (int t = 0; t < th; ++t) { na = nt = 0; sweep(); w = std::min(3.0, std::max(0.02, w*(na > 0.5*nt ? 1.03 : 0.97))); }
    Stats E, M; double m2 = 0, m4 = 0; const auto t0 = std::chrono::steady_clock::now(); na = nt = 0;
    for (int t = 0; t < ms; ++t) { sweep(); double e = 0; Fl a{}; for (std::int64_t s = 0; s < V; ++s) { for (int m = 0; m < 4; ++m) e += dot(f[s], f[lat.neighbor_fwd(s,m)]); for (int j = 0; j < n10; ++j) a[j] += f[s][j]/V; }
      const double q = dot(a, a); E.add(e/(4*V)); M.add(std::sqrt(q)); m2 += q/ms; m4 += q*q/ms; }
    std::printf("%.5f  %.6f %.1e %.1f  %.5f %.1e  %.4f  %.3f %.3f  %.2f %.3f\n", k2/2, E.mean(), E.tau_error(), E.tau_int(), M.mean(), M.tau_error(), m4/(m2*m2), E.susceptibility(4.0*V), M.susceptibility(double(V)), double(na)/nt,
                1e3*std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count()/ms); std::fflush(stdout); }
  return 0;
}
int main(int c, char** v) { const char* g = std::getenv("GRP");
  if (g && !std::strcmp(g, "2O")) { if (std::getenv("OS_TEST")) { const M4 m; const Hop h(Group::O); Xo R(3); double d = 0, e = 0; for (int i = 0; i < 1000; ++i) { const Quat a = gh::orbit::unit(Quat{R.gauss(), R.gauss(), R.gauss(), R.gauss()}), b = gh::orbit::unit(Quat{R.gauss(), R.gauss(), R.gauss(), R.gauss()});
        d = std::max(d, std::fabs(dot(m.phi0, m.rot(a, m.phi0))-h(a))); const auto p = m.rot(b, m.rot(a, m.phi0)), q = m.rot(b, m.phi0); e = std::max(e, std::fabs(dot(p, q)-h(a))); }
      std::printf("max |phi.phi' - W(U)| %.1e, invariance %.1e\n", d, e); return 0; }
    return run<M4>(c, v); }
  return g && !std::strcmp(g, "2I") ? run<M6>(c, v) : run<M3>(c, v); }
