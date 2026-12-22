// STAGE 4: SU(2) + DYNAMICAL real spin-3 Higgs, |phi|=1, with the potential that selects 2T. Mixed-phase locator as orbit_mixed.
//   S = beta sum_p (1 - 1/2 Tr U_p) - 2 kappa sum phi_x.D(U)phi_{x+mu} + r kappa sum_x V2(phi_x)      (f2 = r kappa)
//   V2 = 0 on the 2T orbit, 4/21 on the U(1) orbit. r -> infinity is the orbit-locked model of orbit_mixed.
// Link update: 4 local Metropolis hits, then heatbath over U -> hU, h in 2T, including the hopping term, Gaussian term by accept/reject.
// phi update: Metropolis on S^6 (6 hits). The 2T used in the jumps is g 2T g^-1 with g = frame2T(phi_x), a function of
// phi_x only. (An earlier version instead gauge-rotated phi_x towards xyz approximately; that kept memory of the old frame and biased W by 0.6%.)
//   orbit_pot <L> <T> <kappa> <r> <e0> <a_init> [therm=4000] [meas=20000] [seed=1]
// OM_FREE=1: canonical at beta=a_init.  OM_START=cold|hot|slab.  OP_U1=1: start phi on the U(1) orbit.
#include "orbit/spin3.hpp"
#include "orbit/xoshiro.hpp"
#include "measure/observables.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
using namespace gh; using namespace gh::orbit;
int main(int c, char** v) {
  if (c < 7) { std::fprintf(stderr, "usage: %s L T kappa r e0 a_init [therm meas seed]\n", v[0]); return 1; }
  const std::vector<Quat> H = group_elements(Group::T); const int nh = H.size();
  const int L = atoi(v[1]), T = atoi(v[2]); const double kap = atof(v[3]), f2 = atof(v[4])*kap, e0 = atof(v[5]); double a = atof(v[6]);
  const int th = c > 7 ? atoi(v[7]) : 4000, ms = c > 8 ? atoi(v[8]) : 20000; Xo R(c > 9 ? strtoull(v[9], 0, 10) : 1);
  const bool fre = std::getenv("OM_FREE"); const char* st = std::getenv("OM_START"); if (!st) st = fre ? "cold" : "slab";
  Lattice<4> lat({L, L, L, T}); const std::int64_t V = lat.vol; const double Np = double(lat.n_plaq()), A0 = e0*Np;
  S3 xyz{}; xyz[9] = 1/std::sqrt(6.0);
  std::array<S3, 7> E{}; { int k = 0;            // orthonormal basis of traceless tensors
    for (int i = 0; i < 10 && k < 7; ++i) { S3 t{}; t[i] = 1;
      for (int e = 0; e < 3; ++e) { S3 n{};      // trace directions: sym(delta_ab e_c), made orthogonal by hand (they are: distinct e)
        for (int j = 0; j < 10; ++j) { const int* o = kO[j]; n[j] = ((o[0]==o[1])*(o[2]==e) + (o[0]==o[2])*(o[1]==e) + (o[1]==o[2])*(o[0]==e))/3.0; }
        const double p = dot(t, n)/dot(n, n); for (int j = 0; j < 10; ++j) t[j] -= p*n[j]; }
      for (int m = 0; m < k; ++m) { const double p = dot(t, E[m]); for (int j = 0; j < 10; ++j) t[j] -= p*E[m][j]; }
      const double n2 = dot(t, t); if (n2 > 1e-9) { for (double& x : t) x /= std::sqrt(n2); E[k++] = t; } }
    if (k != 7) return 9; }
  std::vector<Quat> U(4*V); std::vector<S3> f(V, xyz);
  if (std::getenv("OP_U1")) { S3 z{}; z[2] = 1; z[7] = z[8] = 0; z[4] = -0.5; z[8] = 0; z = S3{0,0,1,0,-0.5,0,-0.5,0,0,0}; const double n = std::sqrt(dot(z,z)); for (double& x : z) x /= n; f.assign(V, z); }
  for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m)
    if (!strcmp(st, "hot") || (!strcmp(st, "slab") && s/(V/T) < T/2)) U[4*s+m] = H[std::min(nh-1, int(R()*nh))];
  auto lk = [&](std::int64_t s, int m) -> Quat& { return U[4*s+m]; };
  auto F = [&](std::int64_t s, int m) { return lat.neighbor_fwd(s, m); }; auto B = [&](std::int64_t s, int m) { return lat.neighbor_bwd(s, m); };
  auto totA = [&] { double t = 0; for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) for (int n = m+1; n < 4; ++n)
    t += 1 - (lk(s,m) * lk(F(s,m),n) * dag(lk(F(s,n),m)) * dag(lk(s,n))).w; return t; };
  double A = totA(), w = 0.3, wf = 0.2; const double is2 = fre ? 0.0 : 1.0/(0.05*Np); long na = 0, nt = 0, nf = 0, ntf = 0, nj = 0, njt = 0;
  std::vector<double> cum(nh); std::vector<S3> hf(nh); std::vector<Quat> K(nh);
  auto sweep = [&] {
    for (std::int64_t s = 0; s < V; ++s) {
      const Quat g0 = frame2T(f[s]); for (int i = 0; i < nh; ++i) { K[i] = g0*H[i]*dag(g0); hf[i] = act(dag(K[i]), f[s]); }
      for (int m = 0; m < 4; ++m) {
        Quat S{0,0,0,0}; const std::int64_t g = F(s, m);
        for (int n = 0; n < 4; ++n) if (n != m) { const std::int64_t d = B(s, n), gd = B(g, n);
          S = S + lk(g,n) * dag(lk(F(s,n),m)) * dag(lk(s,n)) + dag(lk(gd,n)) * dag(lk(d,m)) * lk(d,n); }
        Quat u = lk(s, m); S3 y = act(u, f[g]); double p = (u*S).w, h = dot(f[s], y);
        for (int k = 0; k < 4; ++k) {
          const Quat q = unit({1.0, w*(2*R()-1), w*(2*R()-1), w*(2*R()-1)}), x = q * u; const double np = (x*S).w, dA = p - np;
          const S3 yn = act(q, y); const double xh = dot(f[s], yn);
          const double dW = a*dA + is2*dA*(A - A0 + 0.5*dA) - 2*kap*(xh - h); ++nt;
          if (dW <= 0 || R() < std::exp(-dW)) { u = x; p = np; h = xh; y = yn; A += dA; ++na; } }
        const Quat X = u*S; double tot = 0, mx = -1e300;
        for (int i = 0; i < nh; ++i) { cum[i] = a*(K[i].w*X.w - K[i].x*X.x - K[i].y*X.y - K[i].z*X.z) + 2*kap*dot(hf[i], y); mx = std::max(mx, cum[i]); }
        for (int i = 0; i < nh; ++i) { tot += std::exp(cum[i] - mx); cum[i] = tot; }
        const double r = R()*tot; int i = 0; while (i + 1 < nh && cum[i] < r) ++i;
        const Quat x = K[i]*u; const double dA = p - (x*S).w, dW = is2*dA*(A - A0 + 0.5*dA); ++njt;
        if (dW <= 0 || R() < std::exp(-dW)) { nj += std::fabs(dA) > 1e-9; u = x; A += dA; }
        lk(s, m) = unit(u);
      } }
    for (std::int64_t s = 0; s < V; ++s) {
      S3 J{}; for (int m = 0; m < 4; ++m) { const S3 p = act(lk(s,m), f[F(s,m)]), q = act(dag(lk(B(s,m),m)), f[B(s,m)]); for (int j = 0; j < 10; ++j) J[j] += p[j] + q[j]; }
      double e = -2*kap*dot(f[s], J) + f2*V2(f[s]);
      for (int k = 0; k < 6; ++k) { S3 x = f[s]; for (const S3& b : E) { const double z = wf*R.gauss(); for (int j = 0; j < 10; ++j) x[j] += z*b[j]; }
        const double n = 1/std::sqrt(dot(x, x)); for (double& t : x) t *= n;
        const double en = -2*kap*dot(x, J) + f2*V2(x); ++ntf; if (en <= e || R() < std::exp(e - en)) { f[s] = x; e = en; ++nf; } }
    } };
  double run = 0; int nr = 0; const double A1 = totA();
  for (int t = 0; t < th; ++t) { na = nt = nf = ntf = 0; sweep(); w = std::min(2.0, std::max(0.01, w*(na > 0.5*nt ? 1.03 : 0.97)));
    wf = std::min(2.0, std::max(0.01, wf*(nf > 0.4*ntf ? 1.03 : 0.97)));
    if (t == 0) std::fprintf(stderr, "A drift after one sweep %.2e (start %.1f)\n", A - totA(), A1);
    A = totA(); if (!fre && t < th*4/5) { run += A - A0; if (++nr == 50) { a += 0.5*is2*run/nr; run = 0; nr = 0; } } }
  Stats sA, sP, sW, sV; std::vector<double> prof(T, 0.0); const auto t0 = std::chrono::steady_clock::now(); nj = njt = 0;
  for (int t = 0; t < ms; ++t) { sweep(); if (t % 100 == 0) A = totA(); sA.add(a + is2*(A - A0)); sP.add(1 - A/Np);
    if (t % 50 == 0) { double k = 0, q = 0; for (std::int64_t s = 0; s < V; ++s) { q += V2(f[s]); for (int m = 0; m < 4; ++m) k += dot(f[s], act(lk(s,m), f[F(s,m)])); }
      sW.add(k/(4*V)); sV.add(q/V);
      for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 3; ++m) for (int n = m+1; n < 3; ++n)
        prof[s/(V/T)] += (lk(s,m) * lk(F(s,m),n) * dag(lk(F(s,n),m)) * dag(lk(s,n))).w; } }
  const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); double lo = 9, hi = -9;
  for (double x : prof) { x /= (3.0*V/T)*((ms + 49)/50); lo = std::min(lo, x); hi = std::max(hi, x); }
  std::printf("# grp L T kappa e0 | b(e0) err tau | plaq perr | slice_min slice_max | ms/sweep | W werr | r V2 err jumps\n");
  std::printf("2T %d %d %.4f %.4f  %.5f %.5f %.1f  %.5f %.5f  %.3f %.3f  %.2f  %.5f %.5f  %s %.5f %.5f %.4f\n", L, T, kap, e0, sA.mean(), sA.tau_error(), sA.tau_int(),
              sP.mean(), sP.tau_error(), lo, hi, 1e3*sec/ms, sW.mean(), sW.tau_error(), v[4], sV.mean(), sV.tau_error(), double(nj)/njt);
}
