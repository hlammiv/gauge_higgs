// SU(3) + DYNAMICAL complex (6,0) Higgs, |phi| = 1, with the potential that selects Sigma(1080) (orbit/sextic.hpp). Canonical runs.
//   S = beta sum_p (1 - 1/3 Re Tr U_p) - 2 kappa sum Re phi_x^dag D(U) phi_{x+mu} + r kappa sum_x [V(phi_x) + s (1 - Re I3(phi_x))],   V = Tr rho_3^2 - 1/10,  s = OP_S (default 0.2)
// s = 0: r -> infinity leaves a global-U(1)_Phi phase that the locked model does not have. s > 0 fixes it up to Z3 (a per-site Z3 phase costs of order kappa per link, so it is frozen for kappa >~ 5):
// r -> infinity is then the locked model of orbit_mixed_su3.
// Updates: links 4 Metropolis hits; jumps U -> hU, h in Sigma(1080), drawn from the plaquette weight and accepted with the change of the hopping term; phi: 10 Metropolis hits on S^55.
// Before the links of a site are updated the site is gauge rotated so that |<phi_0|phi_x>| is maximal (deterministic function of phi_x, unique up to H close to the orbit). Jumps are made only
// if V(phi_x) < 0.02, where that maximum exists, so the decision and the jump set g H g^dag depend on phi_x only and detailed balance holds.
//   orbit_pot_su3 <L> <T> <kappa> <r> <beta> <cold|hot> [therm=300] [meas=1000] [seed=1]      hot = random H links.  OP_NOJUMP=1: no jumps (test).  OP_PHI=random|s72|x6|quad: other starts for phi.
#include "orbit/sextic.hpp"
#include "measure/observables.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
using namespace gh; using namespace gh::su3; typedef Sextic::P6 P6;
static M3 expi(const double* a) {   // exp(i a_k T_k), Taylor with scaling; cheaper for small a
  double am = 0; for (int k = 0; k < 8; ++k) am = std::max(am, std::fabs(a[k])); const int ns = am < .02 ? 0 : 4, no = am < 1e-4 ? 3 : am < .02 ? 7 : 12; M3 X{}; const double s = 1.0/(1 << ns), l = a[7]/std::sqrt(3.0); auto set = [&](int x, int y, double re, double im) { X.r[3*x+y] = -im*s; X.i[3*x+y] = re*s; };
  set(0,0,(a[2]+l)/2,0); set(1,1,(-a[2]+l)/2,0); set(2,2,-l,0); set(0,1,a[0]/2,-a[1]/2); set(1,0,a[0]/2,a[1]/2); set(0,2,a[3]/2,-a[4]/2); set(2,0,a[3]/2,a[4]/2); set(1,2,a[5]/2,-a[6]/2); set(2,1,a[5]/2,a[6]/2);
  M3 e = one(), t = one(); for (int k = 1; k <= no; ++k) { t = t*X; for (int i = 0; i < 9; ++i) { t.r[i] /= k; t.i[i] /= k; } add(e, t); } for (int k = 0; k < ns; ++k) e = e*e; return reunit(e); }
int main(int c, char** v) {
  if (c < 7) { std::fprintf(stderr, "usage: %s L T kappa r beta cold|hot [therm meas seed]\n", v[0]); return 1; }
  const Orbit3 O("S1080"); const Sextic S(O); const int L = atoi(v[1]), T = atoi(v[2]); const double kap = atof(v[3]), f = atof(v[4])*kap, be = atof(v[5]); const bool jumps = !std::getenv("OP_NOJUMP");
  const int th = c > 7 ? atoi(v[7]) : 300, ms = c > 8 ? atoi(v[8]) : 1000; Xo R(c > 9 ? strtoull(v[9], 0, 10) : 1); Lattice<4> lat({L, L, L, T}); const std::int64_t V = lat.vol; const double Np = double(lat.n_plaq());
  std::vector<M3> U(4*V, one()); std::vector<P6> ph(V, S.phi0); const bool rp = std::getenv("OP_PHI");
  if (v[6][0] == 'h') for (auto& u : U) u = O.H[std::min(O.H.size()-1, std::size_t(R()*O.H.size()))]; if (rp && strcmp(std::getenv("OP_PHI"), "random")) { const std::string w = std::getenv("OP_PHI"); P6 q; q.fill(0); auto set = [&](double x, int a, int b) { const int i = S.ix[a][b]; q[i] = x/S.n[i]; };   // wrong shapes: s72 = Sigma(72x3) sextic, x6, quad = (x^2+y^2+z^2)^3
    if (w == "x6") set(1,6,0); else { set(1,6,0); set(1,0,6); set(1,0,0); if (w == "s72") { set(-10,3,3); set(-10,0,3); set(-10,3,0); } else if (w == "quad") { set(3,4,2); set(3,2,4); set(3,4,0); set(3,2,0); set(3,0,4); set(3,0,2); set(6,2,2); } else return 1; }
    S.normalize(q); ph.assign(V, q); }
  else if (rp) for (auto& p : ph) { for (C& x : p) x = {R.gauss(), R.gauss()}; S.normalize(p); }
  auto lk = [&](std::int64_t s, int m) -> M3& { return U[4*s+m]; }; auto F = [&](std::int64_t s, int m) { return lat.neighbor_fwd(s, m); }; auto B = [&](std::int64_t s, int m) { return lat.neighbor_bwd(s, m); };
  std::vector<P6> tg(8); for (int a = 0; a < 8; ++a) { double x[8] = {}; const double e = 1e-4; x[a] = e; const P6 p = S.act(expi(x), S.phi0); x[a] = -e; const P6 q = S.act(expi(x), S.phi0); for (int k = 0; k < 28; ++k) tg[a][k] = (p[k]-q[k])/(2*e); }   // d/da D(exp(i a T))phi_0, norm^2 = 18/8
  double w = 0.3, wf = 0.05; long na = 0, nt = 0, nf = 0, ntf = 0, nj = 0, njt = 0, ng = 0, ngt = 0; std::vector<Orbit3::V8> scr(O.nk/8);
  const double sc = std::getenv("OP_S") ? atof(std::getenv("OP_S")) : 0.2; auto pot = [&](const P6& p) { return S.Vf(p) + (sc != 0 ? sc*(1 - S.ReI3(p)) : 0.0); };
  std::vector<Sextic::Poly> py(V); for (std::int64_t s = 0; s < V; ++s) py[s] = S.poly(ph[s]);
  const double Vc = 0.02; long nfail = 0;   // jumps are allowed iff V(phi_x) < Vc: depends on phi_x only. (Every sextic with V < .025 found by descent lies near the Sigma(1080) orbit.)
  auto climb = [&](const P6& f0, M3& G) { const Sextic::Poly q0 = S.poly(f0); P6 p = S.actf(G, q0); double o = 0; for (int it = 0; it < 60; ++it) { const C z = S.dot(S.phi0, p); o = std::abs(z); const C u = o > 1e-6 ? z/o : C(1); double a[8], n = 0; for (int k = 0; k < 8; ++k) { a[k] = -(std::conj(u)*S.dot(tg[k], p)).real()/2.25/std::max(o, .3); n = std::max(n, std::fabs(a[k])); }
      if (n < 1e-8) break; if (n > .5) for (double& x : a) x *= .5/n; G = reunit(expi(a)*G); p = S.actf(G, q0); } return o; };
  auto fix = [&](std::int64_t s) { if (S.Vf(ph[s]) >= Vc) return 0.0; M3 G = one(); const P6 f0 = ph[s]; double o = climb(f0, G); for (int t = 0; o < .8 && t < 200; ++t) { G = haar(R); o = climb(f0, G); } if (o < .8) { ++nfail; return 0.0; }   // restart until the true maximum (unique up to H) is found
    ph[s] = S.actf(G, S.poly(f0)); py[s] = S.poly(ph[s]); const M3 Gd = dag(G); for (int m = 0; m < 4; ++m) { lk(s,m) = reunit(G*lk(s,m)); const std::int64_t b = B(s,m); lk(b,m) = reunit(lk(b,m)*Gd); } return o; };
  auto sweep = [&] { for (std::int64_t s = 0; s < V; ++s) {
      const double ov = fix(s); ++ngt; ng += ov > .8; const Sextic::Dual d = S.dual(ph[s]);
      for (int m = 0; m < 4; ++m) { M3 A{}; const std::int64_t g = F(s, m); for (int n = 0; n < 4; ++n) if (n != m) { const std::int64_t b = B(s, n), gb = B(g, n); add(A, lk(g,n)*dag(lk(s,n)*lk(F(s,n),m))); add(A, dag(lk(b,m)*lk(gb,n))*lk(b,n)); }
        M3 u = lk(s, m); double p = retr(u, A)/3, h = S.hopf(d, u, py[g]);
        for (int k = 0; k < 4; ++k) { const M3 x = small(R, w)*u; const double np = retr(x, A)/3, xh = S.hopf(d, x, py[g]), dW = be*(p-np) - 2*kap*(xh-h); ++nt; if (dW <= 0 || R() < std::exp(-dW)) { u = x; p = np; h = xh; ++na; } }
        if (jumps && ov > .8) { const M3 x = O.elem(O.draw(u*A, be/3, scr.data(), R))*u; const double xh = S.hopf(d, x, py[g]), dW = -2*kap*(xh-h); ++njt; if (dW <= 0 || R() < std::exp(-dW)) { u = x; ++nj; } }
        lk(s, m) = reunit(u); }
      P6 J; J.fill(0); for (int m = 0; m < 4; ++m) { const P6 a = S.actf(lk(s,m), py[F(s,m)]), b = S.actf(dag(lk(B(s,m),m)), py[B(s,m)]); for (int k = 0; k < 28; ++k) J[k] += a[k]+b[k]; }
      double e = -2*kap*S.dot(ph[s], J).real() + f*pot(ph[s]); auto tryp = [&](const P6& x) { const double en = -2*kap*S.dot(x, J).real() + f*pot(x); if (en <= e || R() < std::exp(e-en)) { ph[s] = x; e = en; return 1; } return 0; };
      for (int k = 0; k < 10; ++k) { P6 x = ph[s]; for (C& z : x) { const double r = wf*std::sqrt(-2*std::log(R())), t = 6.283185307179586*R(); z += C(r*std::cos(t), r*std::sin(t)); } S.normalize(x); ++ntf; nf += tryp(x); }
      py[s] = S.poly(ph[s]); } };
  auto plq = [&](std::int64_t s, int m, int n) { return retr(lk(s,m)*lk(F(s,m),n), dag(lk(s,n)*lk(F(s,n),m)))/3; };
  for (int t = 0; t < th; ++t) { na = nt = nf = ntf = 0; sweep(); w = std::min(2.0, std::max(1e-3, w*(na > .5*nt ? 1.03 : .97))); wf = std::min(2.0, std::max(1e-3, wf*(nf > .35*ntf ? 1.03 : .97))); }
  Stats sP, sW, sV, sF; nj = njt = ng = ngt = 0; const auto t0 = std::chrono::steady_clock::now();
  for (int t = 0; t < ms; ++t) { sweep(); double P = 0, k = 0, q = 0, q3 = 0; for (std::int64_t s = 0; s < V; ++s) { for (int m = 0; m < 4; ++m) for (int n = m+1; n < 4; ++n) P += plq(s, m, n); q += S.Vf(ph[s]); q3 += pot(ph[s]); if (t % 5 == 0) for (int m = 0; m < 4; ++m) k += S.hopf(S.dual(ph[s]), lk(s,m), py[F(s,m)]); }
    sP.add(P/Np); sV.add(q/V); sF.add(q3/V); if (t % 5 == 0) sW.add(k/(4*V)); }
  if (nfail) std::fprintf(stderr, "WARNING: %ld site visits with V < Vc but no overlap > .8\n", nfail);
  std::printf("# L T kappa r beta start | plaq err tau | hop err | V err tau | near-orbit fraction, jump acceptance | ms/sweep | V + s(1 - Re I3) err tau (the derivative of the action by r kappa)\n%d %d %g %s %g %s  %.6f %.6f %.1f  %.6f %.6f  %.9f %.9f %.1f  %.4f %.3f  %.1f  %.9f %.9f %.1f\n", L, T, kap, v[4], be, v[6], sP.mean(), sP.tau_error(), sP.tau_int(), sW.mean(), sW.tau_error(),
    sV.mean(), sV.tau_error(), sV.tau_int(), double(ng)/ngt, njt ? double(nj)/njt : 0, 1e3*std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count()/ms, sF.mean(), sF.tau_error(), sF.tau_int());
}
