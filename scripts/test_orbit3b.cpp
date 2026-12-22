// independent checks for Sigma(1080): W from the older general-representation code; exact one-link <W> at beta=0 by Haar sampling (character formula only)
#include "orbit/orbit_su3.hpp"
#include "rep/rep_general.hpp"
#include "action/vacuum_alignment.hpp"
#include <cstdio>
#include <cstdlib>
using namespace gh; using namespace gh::su3;
int main(int c, char** v) { const Orbit3 o("S1080"); Xo R(11);
  if (c > 1) { const int N = atoi(v[1]); const double ks[4] = {0.5, 1, 1.5, 2}; double z[4] = {}, w[4] = {}, zz[4] = {}, ww[4] = {}, zw[4] = {};
    for (int i = 0; i < N; ++i) { const double x = o.hop_ref(haar(R)); for (int k = 0; k < 4; ++k) { const double p = std::exp(2*ks[k]*x); z[k] += p; w[k] += p*x; zz[k] += p*p; ww[k] += p*p*x*x; zw[k] += p*p*x; } }
    for (int k = 0; k < 4; ++k) { const double m = w[k]/z[k]; std::printf("one-link kappa %.1f  <W> = %.5f +- %.5f\n", ks[k], m, std::sqrt(ww[k] - 2*m*zw[k] + m*m*zz[k])/z[k]); } return 0; }
  GeneralRep<3> rep({6}); const auto sv = singlet_vev<3>(rep, close_group<3>(gens_Sigma1080())); const auto& f = sv.vev; const int d = rep.d; double e = 0, n = f.norm2();
  for (int t = 0; t < 20; ++t) { const M3 U = haar(R); Cmat<3> u; for (int x = 0; x < 3; ++x) for (int y = 0; y < 3; ++y) u(x,y) = C(U.r[3*x+y], U.i[3*x+y]);
    const auto D = rep.rep_matrix(u); C s = 0; for (int i = 0; i < d; ++i) for (int j = 0; j < d; ++j) s += std::conj(f(i))*D(i,j)*f(j); e = std::max(e, std::fabs(s.real()/n - o.hop(U))); }
  std::printf("W vs GeneralRep(6): max difference %.1e\n", e); }
