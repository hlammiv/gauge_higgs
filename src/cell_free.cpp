// Exact effective action of a fixed configuration h of discrete links (SU(3) groups): U_l = h_l M_l, M_l in the cell of h = 1 (nearest element), weight exp(2 kappa W(M_l)).
//   F(beta) = -ln < exp(-beta S) >/V = int_0^beta <S>_b db /V, S = sum_p (1 - Re Tr U_p/3); <S>_b by Monte Carlo over M at Gauss-Legendre nodes. Compared with the leading order in 1/kappa.
// CF_MF=<tau>: mean-field version instead: every link fluctuates in the field of the MEAN matrices <M> of its neighbours (self-consistent, running average over tau sweeps); dF_MF/dbeta = S of the means (stationarity), so the same quadrature gives F_MF >= F.
// CF_ONE=<r>: local version, one step: every link exact in the field of its staples with the neighbours replaced by r (number). F1 = beta(6 + 3 r^4 sum_p ReTr h_p/3) - sum_l ln z_l; same range as the leading order.
//   cell_free <group> <L> <config file | cold | hot> <kappa> <beta> <sweeps per node> <seed> [nodes=6]
#define main heff_main
#include "heff.cpp"
#undef main
#include "orbit/orbit_su3.hpp"
using namespace gh::su3;
int main(int c, char** v) {
  if (c < 8) { std::fprintf(stderr, "usage: cell_free group L config kappa beta sweeps seed [nodes]\n"); return 1; }
  const std::string g = v[1]; const int L = atoi(v[2]); const double kap = atof(v[4]), beta = atof(v[5]); const int sw = atoi(v[6]), nn = c > 8 ? atoi(v[8]) : 6; Xo R(strtoull(v[7], 0, 10));
  const int ord = g == "S108" ? 108 : g == "S216" ? 216 : g == "S648" ? 648 : 1080; const double C2 = g == "S108" ? 8 : g == "S216" ? 12 : g == "S648" ? 15 : 18, c0 = 4./3*8/C2, g0 = 8/(4*C2);
  const Tables<3> G(g == "S108" ? gens_Sigma108() : g == "S216" ? gens_Sigma216() : g == "S648" ? gens_Sigma648() : gens_Sigma1080(), ord); const Orbit3 O(g);
  Lattice<4> lat({L, L, L, L}); const std::int64_t V = lat.vol; std::vector<Id> h(4*V, 0);
  const std::string w = v[3]; if (w == "hot") for (auto& x : h) x = G.rnd(R); else if (w != "cold") { FILE* f = std::fopen(v[3], "rb"); int hd[2]{}; if (!f || std::fread(hd, 4, 2, f) != 2 || hd[1] != G.n || L % hd[0]) { std::fprintf(stderr, "bad config\n"); return 1; }
    const int l = hd[0]; std::vector<Id> q(4ll*l*l*l*l); if (std::fread(q.data(), sizeof(Id), q.size(), f) != q.size()) return 1; std::fclose(f); std::array<int, 4> x; for (std::int64_t s = 0; s < V; ++s) { lat.coords(s, x); std::int64_t y = 0; for (int i = 3; i >= 0; --i) y = y*l + x[i]%l; for (int m = 0; m < 4; ++m) h[4*s+m] = q[4*y+m]; } }
  auto mat = [&](Id a) { M3 m; for (int k = 0; k < 9; ++k) { m.r[k] = G.el[a][k]; m.i[k] = G.el[a][9+k]; } return m; };
  { double bad = 0; for (int i = 0; i < 200; ++i) { const Id a = G.rnd(R), b = G.rnd(R); const M3 x = mat(a)*mat(b), y = mat(G(a, b)); for (int k = 0; k < 9; ++k) bad = std::max(bad, std::hypot(x.r[k]-y.r[k], x.i[k]-y.i[k])); bad = std::max(bad, std::abs(O.hop(mat(a))-1)); } if (bad > 1e-5) { std::fprintf(stderr, "matrices and tables disagree %g\n", bad); return 1; } }
  double mx = -9; for (auto& x : O.H) { double t = x.r[0]+x.r[4]+x.r[8]; if (t < 2.9999) mx = std::max(mx, t); } const double safe = 3 - (3-mx)/4;   // |1-M|^2 = 6 - 2 Re Tr M: closer to 1 than half the distance to any other element
  auto cell = [&](const M3& m) { const double t = m.r[0]+m.r[4]+m.r[8]; if (t > safe) return true; for (auto& x : O.H) { double a = 0; for (int z = 0; z < 9; ++z) a += x.r[z]*m.r[z]+x.i[z]*m.i[z]; if (a > t + 1e-12) return false; } return true; };
  double a = 0, x = 0; { std::vector<std::array<double, 8>> F(4*V); for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) for (int n = m+1; n < 4; ++n) { const std::int64_t l[4] = {4*s+m, 4*lat.neighbor_fwd(s, m)+n, 4*lat.neighbor_fwd(s, n)+m, 4*s+n}; const Id q[4] = {h[l[0]], h[l[1]], h[l[2]], h[l[3]]}; const Id P = G(G(q[0], q[1]), G.inv[G(q[3], q[2])]), pa = G(G(G.inv[q[0]], P), q[0]), pd = G(G(G.inv[q[3]], P), q[3]);
      a += 1-G.tr[P]; for (int k = 0; k < 8; ++k) { F[l[0]][k] += G.s[P][k]; F[l[1]][k] += G.s[pa][k]; F[l[2]][k] -= G.s[pd][k]; F[l[3]][k] -= G.s[P][k]; } } for (auto& f : F) for (double y : f) x += y*y; a /= V; x /= V; }
  std::vector<M3> hm(4*V), M(4*V, one()), U(4*V); std::vector<double> e(4*V, 1.); for (std::int64_t l = 0; l < 4*V; ++l) U[l] = hm[l] = mat(h[l]);
  auto staple = [&](std::int64_t s, int m) { M3 A{}; for (int n = 0; n < 4; ++n) if (n != m) { const std::int64_t sm = lat.neighbor_fwd(s, m), sn = lat.neighbor_fwd(s, n), d = lat.neighbor_bwd(s, n), dm = lat.neighbor_fwd(d, m);
      add(A, U[4*sm+n]*dag(U[4*s+n]*U[4*sn+m])); add(A, dag(U[4*d+m]*U[4*dm+n])*U[4*d+n]); } return A; };
  auto act = [&] { double t = 0; for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) t += retr(U[4*s+m], staple(s, m)); return 6 - t/(12.*V); };
  std::vector<double> xg(nn), wg(nn); for (int i = 0; i < nn; ++i) { double z = std::cos(M_PI*(i+.75)/(nn+.5)), p1, dp; for (int it = 0; it < 50; ++it) { double p0 = 1; p1 = z; for (int k = 2; k <= nn; ++k) { const double p2 = ((2*k-1)*z*p1-(k-1)*p0)/k; p0 = p1; p1 = p2; } dp = nn*(z*p1-p0)/(z*z-1); z -= p1/dp; } xg[i] = (1-z)/2; wg[i] = 1/((1-z*z)*dp*dp); }
  const double tau = std::getenv("CF_MF") ? atof(std::getenv("CF_MF")) : 0; std::vector<M3> mb(4*V, one());
  if (const char* o1 = std::getenv("CF_ONE")) {   // ln z_l = int_0^1 dlam <(beta/3) r^3 Re Tr(M A_l)>_lam ; r = 0: measure r = <Re Tr M>/3 at beta = 0 first
    double r = atof(o1), w1 = 1.2/std::sqrt(kap*C2/4); std::vector<M3> A(4*V); for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) A[4*s+m] = staple(s, m)*hm[4*s+m];
    auto run = [&](double lam, double& res, double& err) { Stats S; const double f0 = lam*beta/3*r*r*r; for (int t = -sw/5; t < sw; ++t) { double x = 0; long na = 0; for (std::int64_t l = 0; l < 4*V; ++l) { double f = f0*retr(M[l], A[l]);
        for (int k = 0; k < 3; ++k) { const M3 y = reunit(small(R, w1)*M[l]); const double e1 = O.hop(y), f1 = f0*retr(y, A[l]), d = 2*kap*(e1-e[l])+f1-f; if ((d >= 0 || R() < std::exp(d)) && cell(y)) { M[l] = y; e[l] = e1; f = f1; ++na; } }
        x += r > 0 ? beta/3*r*r*r*retr(M[l], A[l]) : (M[l].r[0]+M[l].r[4]+M[l].r[8])/12; } if (t < 0) { if (t % 10 == 0) w1 = std::min(2., w1*(na > 6*V ? 1.1 : .9)); } else S.add(x/V); } res = S.mean(); err = S.tau_error(); };
    double y, er = 0, z = 0; if (r <= 0) { run(0, y, er); r = y; er = 0; } double e2 = 0; for (int q = 0; q < nn; ++q) { run(xg[q], y, er); z += wg[q]*y; e2 += std::pow(wg[q]*er, 2); }
    const double F1 = beta*(6 + 3*std::pow(r, 4)*(6-a)) - z; std::printf("# r %.5f\nF %s %g %g a %.5f x %.5f exact %.5f %.5f LO %.5f\n", r, v[3], kap, beta, a, x, F1, std::sqrt(e2), beta*(6*c0/kap+(1-c0/kap)*a)-beta*beta*g0/kap*x); return 0; }
  double wd = 1.2/std::sqrt(kap*C2/4), Fx = 0, er = 0; std::printf("# %s L=%d %s kappa=%g beta=%g a=%.5f x=%.5f nodes(<S>):", v[1], L, v[3], kap, beta, a, x);
  for (int q = 0; q < nn; ++q) { const double b = beta*xg[q]; Stats S; long na = 0, nt = 0;
    for (int t = -sw/5; t < sw; ++t) { for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) { const std::int64_t l = 4*s+m; const M3 A = staple(s, m)*hm[l]; double f = b/3*retr(M[l], A);   // Re Tr(h M A) = Re Tr(M (A h))
          for (int k = 0; k < 3; ++k) { const M3 y = reunit(small(R, wd)*M[l]); const double e1 = O.hop(y), f1 = b/3*retr(y, A), d = 2*kap*(e1-e[l])+f1-f; ++nt; if ((d >= 0 || R() < std::exp(d)) && cell(y)) { M[l] = y; e[l] = e1; f = f1; ++na; } } if (tau > 0) { const double q1 = 1/std::min(tau, 2.+t+sw/5); for (int k = 0; k < 9; ++k) { mb[l].r[k] += q1*(M[l].r[k]-mb[l].r[k]); mb[l].i[k] += q1*(M[l].i[k]-mb[l].i[k]); } } U[l] = hm[l]*(tau > 0 ? mb[l] : M[l]); }
      if (t < 0) { if (t % 10 == 0) { wd *= na > .5*nt ? 1.1 : .9; wd = std::min(wd, 2.); na = nt = 0; } } else S.add(act()); }
    Fx += beta*wg[q]*S.mean(); er += std::pow(beta*wg[q]*S.tau_error(), 2); std::printf(" %.4f", S.mean()); }
  const double LO = beta*(6*c0/kap + (1-c0/kap)*a) - beta*beta*g0/kap*x; std::printf("\nF %s %g %g a %.5f x %.5f exact %.5f %.5f LO %.5f diff*kappa^2 %.4f\n", v[3], kap, beta, a, x, Fx, std::sqrt(er), LO, (Fx-LO)*kap*kap); }
