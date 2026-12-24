// Single-link weight exp(2 kappa W(U)) of the orbit-locked SU(3) model, exact in kappa: U = h M, h = nearest group element.
//   r = <Re Tr M>/N: every link multiplies the plaquette of h by r, so the first cumulant is beta r^4 to all orders in 1/kappa (leading order: 1 - c0/kappa).
//   v = <sum_a (Im Tr T_a M)^2> (leading order dG^2/(8 kappa C2)): variance that drives the staple^2 term, with r^6 from the other links.
//   link_moments <group> <kappa,...> [samples]
#include "orbit/orbit_su3.hpp"
#include <cstdio>
#include <cstdlib>
#include <sstream>
using namespace gh; using namespace gh::su3;
int main(int c, char** v) { const std::string g = v[1]; const Orbit3 O(g); const int n = c > 3 ? atoi(v[3]) : 200000; Xo R(5);
  const double C2 = g == "S108" ? 8 : g == "S216" ? 12 : g == "S648" ? 15 : 18, c0 = 4./3*8/C2; std::stringstream ks(v[2]); std::string t;
  std::printf("# %s |H|=%zu hop(1)=%.6f\n# kappa  1-c0/kappa  r^4  | b2 factor v r^6/v_LO | 1/3 Re Tr M below .75\n", g.c_str(), O.H.size(), O.hop(one()));
  while (std::getline(ks, t, ',')) { const double k = atof(t.c_str()); M3 U = one(); double e = O.hop(U), w = 1.5/std::sqrt(k*C2/4), A = 0, S = 0; long far = 0;
    for (int i = -2000; i < n; ++i) { for (int j = 0; j < 6; ++j) { const M3 x = j == 5 ? haar(R) : reunit(small(R, w)*U); const double f = O.hop(x); if (f >= e || R() < std::exp(2*k*(f-e))) { U = x; e = f; } }
      if (i < 0) continue; double b = -9; const M3* hb = nullptr; for (auto& h : O.H) { double a = 0; for (int z = 0; z < 9; ++z) a += h.r[z]*U.r[z]+h.i[z]*U.i[z]; if (a > b) { b = a; hb = &h; } }
      const M3 M = dag(*hb)*U; double q = 0, tr = 0; for (int x = 0; x < 3; ++x) { tr += M.i[4*x]; for (int y = 0; y < 3; ++y) { const double re = (M.r[3*x+y]-M.r[3*y+x])/2, im = (M.i[3*x+y]+M.i[3*y+x])/2; q += re*re+im*im; } }
      A += b/3; S += .5*(q-tr*tr/3); far += b/3 < .75; }
    A /= n; S /= n; std::printf("%6.2f  %.4f  %.4f | %.4f | %.4f\n", k, 1-c0/k, A*A*A*A, S/(64/(8*k*C2))*std::pow(A, 6), double(far)/n); std::fflush(stdout); } }
