// 2I version of orbit_pot.cpp: SU(2) + DYNAMICAL real spin-6 Higgs, |phi|=1, with the potential r kappa (V2 + V4) that selects 2I. Mixed-phase locator as orbit_mixed.
//   S = beta sum_p (1 - 1/2 Tr U_p) - 2 kappa sum phi_x.D(U)phi_{x+mu} + r kappa sum_x V2(phi_x)      (f2 = r kappa)
//   V2 = V4 = 0 on the 2I orbit. r -> infinity is the orbit-locked model of orbit_mixed 2I.
// Updates as orbit_pot.cpp: 4 Metropolis hits per link, heatbath over U -> hU with h in g 2I g^-1, g = frame(phi_x) a function of phi_x only;
// phi by Metropolis on S^12 (rotation-covariant proposal).
//   orbit_pot6 <L> <T> <kappa> <r> <e0> <a_init> [therm=4000] [meas=20000] [seed=1]
// OM_FREE=1: canonical at beta=a_init.  OM_START=cold|hot|slab.  OP_WRONG=1: start phi on the |6,6>+ orbit (binary dihedral, order 24).
#include "orbit/spin6.hpp"
#include "orbit/vexp.hpp"
#include "orbit/xoshiro.hpp"
#include "measure/observables.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
using namespace gh; using namespace gh::orbit;
int main(int c, char** v) {
  if (c < 7) { std::fprintf(stderr, "usage: %s L T kappa r e0 a_init [therm meas seed]\n", v[0]); return 1; }
  const std::vector<Quat> H = group_elements(Group::I); const int nh = H.size();
  const int L = atoi(v[1]), T = atoi(v[2]); const double kap = atof(v[3]), f2 = atof(v[4])*kap, e0 = atof(v[5]); double a = atof(v[6]);
  const int th = c > 7 ? atoi(v[7]) : 4000, ms = c > 8 ? atoi(v[8]) : 20000; Xo R(c > 9 ? strtoull(v[9], 0, 10) : 1);
  const bool fre = std::getenv("OM_FREE"); const char* st = std::getenv("OM_START"); if (!st) st = fre ? "cold" : "slab";
  Lattice<4> lat({L, L, L, T}); const std::int64_t V = lat.vol; const double Np = double(lat.n_plaq()), A0 = e0*Np;
  const Spin6 S6m; std::vector<Quat> U(4*V); std::vector<S6> f(V, S6m.ico); if (std::getenv("OP_WRONG")) { S6 z{}; z[11] = 1; f.assign(V, z); }
  for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m)
    if (!strcmp(st, "hot") || (!strcmp(st, "slab") && s/(V/T) < T/2)) U[4*s+m] = H[std::min(nh-1, int(R()*nh))];
  auto lk = [&](std::int64_t s, int m) -> Quat& { return U[4*s+m]; };
  auto F = [&](std::int64_t s, int m) { return lat.neighbor_fwd(s, m); }; auto B = [&](std::int64_t s, int m) { return lat.neighbor_bwd(s, m); };
  auto totA = [&] { double t = 0; for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) for (int n = m+1; n < 4; ++n)
    t += 1 - (lk(s,m) * lk(F(s,m),n) * dag(lk(F(s,n),m)) * dag(lk(s,n))).w; return t; };
  double A = totA(), w = 0.3, wf = 0.2; const double is2 = fre ? 0.0 : 1.0/(0.05*Np); long na = 0, nt = 0, nf = 0, ntf = 0, nj = 0, njt = 0;
  const int n2 = S6m.Hp.size(); std::vector<double> cum(2*n2), ah(13*n2), hh(n2); std::vector<Quat> K(n2);
  auto sweep = [&] {
    for (std::int64_t s = 0; s < V; ++s) {
      const Quat g0 = S6m.frame(f[s]), gi = dag(g0); const S6 psi = S6m.act(gi, f[s]), du = S6m.dual(f[s]);
      std::fill(ah.begin(), ah.end(), 0.0); for (int i = 0; i < n2; ++i) { K[i] = g0*S6m.Hp[i]*gi; const double* M = &S6m.DH[169*i]; double* o = &ah[13*i];
        for (int k = 0; k < 13; ++k) for (int j = 0; j < 13; ++j) o[j] += M[13*k+j]*psi[k]; }
      auto hopv = [&](const Quat& u, const S6& y) { double v[13], t = 0; S6m.values(u, y, v); for (int k = 0; k < 13; ++k) t += du[k]*v[k]; return t; };
      for (int m = 0; m < 4; ++m) {
        Quat S{0,0,0,0}; const std::int64_t g = F(s, m);
        for (int n = 0; n < 4; ++n) if (n != m) { const std::int64_t d = B(s, n), gd = B(g, n);
          S = S + lk(g,n) * dag(lk(F(s,n),m)) * dag(lk(s,n)) + dag(lk(gd,n)) * dag(lk(d,m)) * lk(d,n); }
        Quat u = lk(s, m); double p = (u*S).w, h = hopv(u, f[g]);
        for (int k = 0; k < 4; ++k) {
          const Quat q = unit(Quat{1.0, w*(2*R()-1), w*(2*R()-1), w*(2*R()-1)}), x = q * u; const double np = (x*S).w, dA = p - np;
          const double xh = hopv(x, f[g]);
          const double dW = a*dA + is2*dA*(A - A0 + 0.5*dA) - 2*kap*(xh - h); ++nt;
          if (dW <= 0 || R() < std::exp(-dW)) { u = x; p = np; h = xh; A += dA; ++na; } }
        const Quat X = u*S; double tot = 0, mx = -1e300;
        const S6 y = S6m.act(gi*u, f[g]); for (int i = 0; i < n2; ++i) { double t = 0; for (int k = 0; k < 13; ++k) t += ah[13*i+k]*y[k]; hh[i] = 2*kap*t; }
        for (int i = 0; i < n2; ++i) { const double b = a*(K[i].w*X.w - K[i].x*X.x - K[i].y*X.y - K[i].z*X.z); cum[i] = hh[i] + b; cum[n2+i] = hh[i] - b; }
        for (double x : cum) mx = std::max(mx, x);
        for (double& x : cum) x = vexp(x - mx);
        for (double& x : cum) { tot += x; x = tot; }
        const double r = R()*tot; int i = 0; while (i + 1 < 2*n2 && cum[i] < r) ++i;
        const Quat k1 = K[i % n2]*u, x = i < n2 ? k1 : Quat{-k1.w, -k1.x, -k1.y, -k1.z}; const double dA = p - (x*S).w, dW = is2*dA*(A - A0 + 0.5*dA); ++njt;
        if (dW <= 0 || R() < std::exp(-dW)) { nj += std::fabs(dA) > 1e-9; u = x; A += dA; }
        lk(s, m) = unit(u);
      } }
    for (std::int64_t s = 0; s < V; ++s) {
      S6 J{}; for (int m = 0; m < 4; ++m) { const S6 p = S6m.act(lk(s,m), f[F(s,m)]), q = S6m.act(dag(lk(B(s,m),m)), f[B(s,m)]); for (int j = 0; j < 13; ++j) J[j] += p[j] + q[j]; }
      double e = -2*kap*dot(f[s], J) + f2*S6m.V(f[s]);
      for (int k = 0; k < 6; ++k) { S6 x = f[s]; for (double& t : x) t += wf*R.gauss();
        const double n = 1/std::sqrt(dot(x, x)); for (double& t : x) t *= n;
        const double en = -2*kap*dot(x, J) + f2*S6m.V(x); ++ntf; if (en <= e || R() < std::exp(e - en)) { f[s] = x; e = en; ++nf; } }
    } };
  double run = 0; int nr = 0; const double A1 = totA();
  for (int t = 0; t < th; ++t) { na = nt = nf = ntf = 0; sweep(); w = std::min(2.0, std::max(0.01, w*(na > 0.5*nt ? 1.03 : 0.97)));
    wf = std::min(2.0, std::max(0.01, wf*(nf > 0.4*ntf ? 1.03 : 0.97)));
    if (t == 0) std::fprintf(stderr, "A drift after one sweep %.2e (start %.1f)\n", A - totA(), A1);
    A = totA(); if (!fre && t < th*4/5) { run += A - A0; if (++nr == 50) { a += 0.5*is2*run/nr; run = 0; nr = 0; } } }
  Stats sA, sP, sW, sV; std::vector<double> prof(T, 0.0); const auto t0 = std::chrono::steady_clock::now(); nj = njt = 0;
  for (int t = 0; t < ms; ++t) { sweep(); if (t % 100 == 0) A = totA(); sA.add(a + is2*(A - A0)); sP.add(1 - A/Np);
    if (t % 50 == 0) { double k = 0, q = 0; for (std::int64_t s = 0; s < V; ++s) { q += S6m.V(f[s]); for (int m = 0; m < 4; ++m) k += dot(f[s], S6m.act(lk(s,m), f[F(s,m)])); }
      sW.add(k/(4*V)); sV.add(q/V);
      for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 3; ++m) for (int n = m+1; n < 3; ++n)
        prof[s/(V/T)] += (lk(s,m) * lk(F(s,m),n) * dag(lk(F(s,n),m)) * dag(lk(s,n))).w; } }
  const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); double lo = 9, hi = -9;
  for (double x : prof) { x /= (3.0*V/T)*((ms + 49)/50); lo = std::min(lo, x); hi = std::max(hi, x); }
  std::printf("# grp L T kappa e0 | b(e0) err tau | plaq perr | slice_min slice_max | ms/sweep | W werr | r V err jumps\n");
  std::printf("2I %d %d %.4f %.4f  %.5f %.5f %.1f  %.5f %.5f  %.3f %.3f  %.2f  %.5f %.5f  %s %.5f %.5f %.4f\n", L, T, kap, e0, sA.mean(), sA.tau_error(), sA.tau_int(),
              sP.mean(), sP.tau_error(), lo, hi, 1e3*sec/ms, sW.mean(), sW.tau_error(), v[4], sV.mean(), sV.tau_error(), double(nj)/njt);
  if (std::getenv("OP_SIGN")) {   // +ico and -ico orbits are different, equally deep vacua: count sites on each and links between unlike neighbours
    std::vector<double> x(V); double pl = 0, un = 0, near = 0, wl = 0, wu = 0; for (std::int64_t s = 0; s < V; ++s) { x[s] = dot(S6m.act(dag(S6m.frame(f[s])), f[s]), S6m.ico); pl += x[s] > 0; near += std::fabs(x[s]) > 0.9; }
    for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) { const double h = dot(f[s], S6m.act(lk(s,m), f[F(s,m)])); if (x[s]*x[F(s,m)] < 0) { ++un; wu += h; } else wl += h; }
    std::printf("# sites on +ico %.3f, |overlap|>0.9 %.4f, unlike links %.4f, hop like %.4f unlike %.4f\n", pl/V, near/V, un/(4*V), wl/(4*V-un), un ? wu/un : 0.0); }
}
