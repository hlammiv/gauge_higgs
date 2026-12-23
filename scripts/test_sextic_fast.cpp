#include "orbit/sextic.hpp"
#include <chrono>
#include <cstdio>
using namespace gh; using namespace gh::su3;
int main() { const Orbit3 O("S1080"); const Sextic S(O); Xo R(31); auto rnd = [&] { Sextic::P6 p; for (C& x : p) x = {R.gauss(), R.gauss()}; S.normalize(p); return p; }; double e[4] = {}; auto up = [](double& a, double b) { a = std::max(a, std::fabs(b)); };
  for (int t = 0; t < 100; ++t) { const auto p = rnd(), q = rnd(); const M3 U = haar(R); const auto a = S.act(U, q), b = S.actf(U, S.poly(q)); for (int k = 0; k < 28; ++k) up(e[0], std::abs(a[k]-b[k])); up(e[1], S.hopf(S.dual(p), U, S.poly(q)) - S.dot(p, a).real()); up(e[2], S.V(p)-S.Vf(p)); up(e[3], S.I3(p).real()-S.ReI3(p)); }
  auto tm = [&](auto f) { double s = 0; const auto t = std::chrono::steady_clock::now(); for (int i = 0; i < 20000; ++i) s += f(); static volatile double sink; sink = s; return std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count()/20000*1e9; }; auto p = rnd(); M3 U = haar(R); const auto q = S.poly(p); const auto d = S.dual(p);
  std::printf("fast-plain: act %.0e hop %.0e V %.0e I3 %.0e | ns: act %.0f->%.0f hop %.0f V %.0f->%.0f I3 %.0f dual %.0f\n", e[0], e[1], e[2], e[3], tm([&] { U.r[0] += 1e-13; return S.act(U, p)[3].real(); }), tm([&] { U.r[0] += 1e-13; return S.actf(U, q)[3].real(); }), tm([&] { U.r[0] += 1e-13; return S.hopf(d, U, q); }), tm([&] { p[0] += 1e-13; return S.V(p); }), tm([&] { p[0] += 1e-13; return S.Vf(p); }), tm([&] { p[0] += 1e-13; return S.ReI3(p); }), tm([&] { p[0] += 1e-13; return S.dual(p).r[0][0]; })); }
