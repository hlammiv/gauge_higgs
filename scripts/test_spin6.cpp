// identities for orbit/spin6.hpp
#include "orbit/spin6.hpp"
#include <chrono>
#include <cstdio>
using namespace gh; using namespace gh::orbit;
int main() { Spin6 S; Xo R(3); auto q = [&] { return unit(Quat{R.gauss(), R.gauss(), R.gauss(), R.gauss()}); }; auto rf = [&] { S6 f; for (double& x : f) x = R.gauss(); return unit(f); };
  double e[8] = {}; auto up = [](double& a, double b) { a = std::max(a, std::fabs(b)); }; const Hop hop(Group::I);
  S6 z{}; z[0] = 1; S6 oct{}; for (V3 n : {V3{1,0,0}, V3{0,1,0}, V3{0,0,1}}) { const S6 y = Spin6::Y(n); for (int k = 0; k < 13; ++k) oct[k] += y[k]; } oct = unit(oct); S6 m6{}; m6[11] = 1;
  for (int i = 0; i < 2000; ++i) { const Quat a = q(), b = q(); const S6 f = rf(), g = rf(), x = S.act(a*b, f), y = S.act(a, S.act(b, f)); for (int j = 0; j < 13; ++j) up(e[0], x[j]-y[j]); up(e[1], dot(x,x)-1);
    up(e[2], dot(S.ico, S.act(a, S.ico)) - hop(a)); up(e[3], S.V(x) - S.V(f)); double v[13], t = 0; S.values(a, g, v); const S6 d = S.dual(f); for (int k = 0; k < 13; ++k) t += d[k]*v[k]; up(e[4], t - dot(f, S.act(a, g))); up(e[5], S.V(S.act(a, S.ico))); }
  double fr = 1, fr2 = 1; for (int i = 0; i < 20000; ++i) { const S6 x = S.act(q(), S.ico), r = rf(); fr = std::min(fr, dot(x, S.act(S.frame(x), S.ico))); S6 y; for (int j = 0; j < 13; ++j) y[j] = x[j] + 0.2*r[j]; y = unit(y); fr2 = std::min(fr2, dot(y, S.act(S.frame(y), S.ico))); }
  std::printf("cond %.1f hom %.1e norm %.1e W %.1e V inv %.1e dual %.1e V(2I) %.1e  n(H/pm) %zu\nframe worst overlap: on orbit %.5f, 20%% noise %.4f\n", S.cond, e[0], e[1], e[2], e[3], e[4], e[5], S.Hp.size(), fr, fr2);
  std::printf("V2,V4 at |6,0>: %.6f %.6f (Clebsch^2: %.6f %.6f)  2O: %.1e %.4f (paper 0, 0.136)  |6,6>+: %.4f %.4f\n", S.VJ(z,2), S.VJ(z,4), 14/143., 0.103661, S.VJ(oct,2), S.VJ(oct,4), S.VJ(m6,2), S.VJ(m6,4));
  double mn = 9; for (int i = 0; i < 200; ++i) { S6 f = rf(); double v = S.V(f), w = 0.3; for (int k = 0; k < 20000; ++k) { S6 g = f; for (double& x : g) x += w*R.gauss(); g = unit(g); const double u = S.V(g); if (u < v) { v = u; f = g; } else w = std::max(1e-4, w*0.997); } mn = std::min(mn, v); if (i < 8) std::printf("descent %d: V=%.1e overlap with 2I orbit %.4f\n", i, v, std::fabs(dot(f, S.act(S.frame(f), S.ico)))); if (i == 7) break; }
  auto tm = [&](const char* n, auto fn) { double s = 0; const auto t = std::chrono::steady_clock::now(); for (int i = 0; i < 100000; ++i) s += fn(); std::printf("%s %.0f ns (%.2f)\n", n, std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count()*1e4, s); };
  const S6 f = rf(); Quat a = q(); tm("act", [&] { a.w += 1e-9; return S.act(a, f)[0]; }); tm("V", [&] { return S.V(f); }); tm("frame", [&] { return S.frame(f).w; }); }
