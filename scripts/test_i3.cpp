#include "orbit/sextic.hpp"
#include <cstdio>
using namespace gh; using namespace gh::su3;
int main() { const Orbit3 O("S1080"); const Sextic S(O); Xo R(23); auto rnd = [&] { Sextic::P6 p; for (C& x : p) x = {R.gauss(), R.gauss()}; S.normalize(p); return p; }; double e = 0; for (int t = 0; t < 50; ++t) { const auto p = rnd(); e = std::max(e, std::abs(S.I3(p)-S.I3(S.act(haar(R), p)))); }
  std::printf("I3: %zu terms, |unnormalized I3(phi0)| = %.4e, invariance %.1e\n", S.t3.size(), 1/std::abs(S.i3n), e);
  double rms = 0; for (int t = 0; t < 2000; ++t) rms += std::norm(S.I3(rnd()))/2000; std::printf("rms |I3| random %.3f\n", std::sqrt(rms));
  std::vector<double> end; std::vector<double> vv; for (int t = 0; t < 300; ++t) { auto p = rnd(); double st = .1, v = S.I3(p).real(); for (int i = 0; i < 20000; ++i) { Sextic::P6 g; S.I3(p, &g); for (C& x : g) x = std::conj(x); const double l = S.dot(p, g).real(); double gn = 0; for (int k = 0; k < 28; ++k) { g[k] -= l*p[k]; gn += std::norm(g[k]); } if (gn < 1e-18) break; auto q = p; for (int k = 0; k < 28; ++k) q[k] += st*g[k]; S.normalize(q); const double u = S.I3(q).real(); if (u > v) { v = u; p = q; st *= 1.3; } else if ((st *= .5) < 1e-12) break; } end.push_back(v); vv.push_back(S.V(p)); }
  std::map<int, std::pair<int, double>> h; for (int i = 0; i < 300; ++i) { auto& x = h[int(std::lround(end[i]*1000))]; ++x.first; x.second = vv[i]; } for (auto& [k, x] : h) std::printf("  maximum of Re I3 = %.3f: %d of 300, V there %.4f\n", k/1000., x.first, x.second); }
