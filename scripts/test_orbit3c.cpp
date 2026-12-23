// is the stabilizer of phi_0 exactly H?  (1) W<1 on elements of the larger Sigma groups outside H; (2) local maxima of W from random starts: any with W=1 not in H? (3) curvature at U=1 (8 positive modes = discrete)
#include "orbit/orbit_su3.hpp"
#include <cstdio>
using namespace gh; using namespace gh::su3;
int main(int c, char** v) { const Orbit3 o(v[1]); Xo R(3); auto in = [&](const M3& U) { double m = 0; for (const M3& h : o.H) m = std::max(m, retr(dag(h), U)); return 3 - m; };
  double b = -1; for (const char* g : {"S180", "S216", "S504", "S648", "S1080"}) for (auto& m : close_group<3>(group_spec(g).gens)) { const M3 U = from(m); if (in(U) > 1e-6) b = std::max(b, o.hop_ref(U)); }
  int n1 = 0, bad = 0; double second = -1; for (int t = 0; t < 400; ++t) { M3 U = haar(R); double w = o.hop(U), s = 0.5; while (s > 1e-6) { bool ok = false; for (int k = 0; k < 60; ++k) { const M3 x = small(R, s)*U; const double y = o.hop(x); if (y > w) { w = y; U = reunit(x); ok = true; } } if (!ok) s *= 0.6; }
    if (w > 1 - 1e-6) { ++n1; if (in(U) > 1e-3) ++bad; } else second = std::max(second, w); }
  double lo = 9, hi = 0; for (int t = 0; t < 2000; ++t) { const double e = 1e-3; double a[8], n = 0; for (double& x : a) { x = R.gauss(); n += x*x; } n = std::sqrt(n); for (double& x : a) x *= e/n;   // U = exp(i a.T), T normalized to 1/2
    const double l8 = a[7]/std::sqrt(3.0); const C X[3][3] = {{C((a[2]+l8)/2), C(a[0]/2,-a[1]/2), C(a[3]/2,-a[4]/2)}, {C(a[0]/2,a[1]/2), C((-a[2]+l8)/2), C(a[5]/2,-a[6]/2)}, {C(a[3]/2,a[4]/2), C(a[5]/2,a[6]/2), C(-l8)}};
    M3 U = one(); for (int x = 0; x < 3; ++x) for (int y = 0; y < 3; ++y) { C z = C(0,1)*X[x][y]; for (int k = 0; k < 3; ++k) z -= 0.5*X[x][k]*X[k][y]; U.r[3*x+y] += z.real(); U.i[3*x+y] += z.imag(); }
    const double q = (1 - o.hop(reunit(U)))/(e*e); lo = std::min(lo, q); hi = std::max(hi, q); }
  std::printf("%-6s W on larger groups outside H: max %.3f | 400 climbs: %d reach W=1, %d of them outside H, highest other maximum %.3f | curvature (1-W)/a^2 = %.3f..%.3f (C2/16 = %.3f)\n", v[1], b, n1, bad, second, lo, hi, (o.sp.p*o.sp.p + o.sp.q*o.sp.q + o.sp.p*o.sp.q + 3*(o.sp.p + o.sp.q))/3.0/16); }
