#include "orbit/sextic.hpp"
#include <cstdio>
using namespace gh; using namespace gh::su3;
int main() { const Orbit3 O("S1080"); const Sextic S(O); Xo R(17); double e[4] = {}; auto rnd = [&] { Sextic::P6 p; for (C& x : p) x = {R.gauss(), R.gauss()}; S.normalize(p); return p; };
  for (int t = 0; t < 50; ++t) { const M3 U = haar(R), W = haar(R); const auto p = rnd(), a = S.act(U, p); e[0] = std::max(e[0], std::abs(S.dot(a, a)-1.0)); e[1] = std::max(e[1], std::fabs(S.V(a)-S.V(p))); e[2] = std::max(e[2], std::fabs(S.dot(S.phi0, S.act(U, S.phi0)).real()-O.hop(U)));
    const auto x = S.act(U, S.act(W, p)), y = S.act(U*W, p); for (int k = 0; k < 28; ++k) e[3] = std::max(e[3], std::abs(x[k]-y[k])); }
  std::printf("unitary %.0e, V invariant %.0e, <phi0|D|phi0> = W %.0e, group law %.0e, V(phi0) = %.1e\n", e[0], e[1], e[2], e[3], S.V(S.phi0));
  auto mono = [&](std::vector<std::array<double, 4>> m) { Sextic::P6 p; p.fill(0); for (auto& x : m) { const int i = S.ix[(int)x[1]][(int)x[2]]; p[i] = x[0]/S.n[i]; } S.normalize(p); return p; };
  std::printf("V: Sigma(72x3) sextic %.4f, x^6 %.4f, (xyz)^2 %.4f, (x^2+y^2+z^2)^3 %.4f, x^3y^3+cyc %.4f\n", S.V(mono({{1,6,0,0},{1,0,6,0},{1,0,0,6},{-10,3,3,0},{-10,0,3,3},{-10,3,0,3}})), S.V(mono({{1,6,0,0}})), S.V(mono({{1,2,2,2}})),
    S.V(mono({{1,6,0,0},{1,0,6,0},{1,0,0,6},{3,4,2,0},{3,2,4,0},{3,4,0,2},{3,2,0,4},{3,0,4,2},{3,0,2,4},{6,2,2,2}})), S.V(mono({{1,3,3,0},{1,0,3,3},{1,3,0,3}})));
  int zero = 0, same = 0, other = 0; double av = 0; std::vector<double> stuck; for (int t = 0; t < 300; ++t) { auto p = rnd(); av += S.V(p)/300; double st = 0.5, v = S.V(p); for (int i = 0; i < 6000 && v > 1e-11; ++i) { Sextic::P6 g; S.V(p, &g); const C l = S.dot(p, g); for (int k = 0; k < 28; ++k) g[k] -= l*p[k]; auto q = p; for (int k = 0; k < 28; ++k) q[k] -= st*g[k]; S.normalize(q); const double u = S.V(q); if (u < v) { v = u; p = q; st *= 1.3; } else if ((st *= 0.5) < 1e-12) break; }
    if (v > 1e-8) { stuck.push_back(v); continue; } ++zero; double best = 0; for (int s = 0; s < 40 && best < 1-1e-5; ++s) { M3 U = haar(R); double w = std::abs(S.dot(p, S.act(U, S.phi0))), a = 0.5; int bad = 0; while (a > 1e-4) { const M3 x = small(R, a)*U; const double y = std::abs(S.dot(p, S.act(x, S.phi0))); if (y > w) { w = y; U = reunit(x); bad = 0; } else if (++bad > 25) { a *= 0.6; bad = 0; } } best = std::max(best, w); }
    best > 1-1e-5 ? ++same : ++other; }
  std::sort(stuck.begin(), stuck.end()); std::printf("average V %.4f; 300 descents: %d reach V=0, of these %d on the Sigma(1080) orbit, %d not; %zu stop higher (V = %.4f ... %.4f)\n", av, zero, same, other, stuck.size(), stuck.empty() ? 0 : stuck.front(), stuck.empty() ? 0 : stuck.back()); }
