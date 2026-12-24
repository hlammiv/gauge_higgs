// How far must the continuous fluctuations M reach? (docs/stage28_onelink.md) A full-theory configuration U = h M is generated; all h are then fixed except one link l.
// Exact conditional probability of h_l given the other h = average of its heatbath probabilities while the M fluctuate. Compared: only the M within R plaquette shells of l fluctuate, the others are replaced by r.
//   shells <group> <L> <kappa> <r> <beta> <hot> <therm> <links> <seed>     prints for each link and R: KL divergence to the largest R (nats), and the fit slope of ln p
#define main heff_main
#include "heff.cpp"
#undef main
#include "orbit/orbit_su3.hpp"
using namespace gh::su3;
int main(int c, char** v) {
  const std::string g = v[1]; const int L = atoi(v[2]), th = atoi(v[7]), ms = atoi(v[8]); const double kap = atof(v[3]), r = atof(v[4]), beta = atof(v[5]); Xo R(strtoull(v[9], 0, 10));
  const int ord = g == "S108" ? 108 : g == "S216" ? 216 : g == "S648" ? 648 : 1080; const double C2 = g == "S108" ? 8 : g == "S216" ? 12 : g == "S648" ? 15 : 18;
  const Tables<3> G(g == "S108" ? gens_Sigma108() : g == "S216" ? gens_Sigma216() : g == "S648" ? gens_Sigma648() : gens_Sigma1080(), ord); const Orbit3 O(g);
  Lattice<4> lat({L, L, L, L}); const std::int64_t V = lat.vol; std::vector<Id> h(4*V, 0); const std::string w = v[6];
  if (w == "hot") for (auto& x : h) x = G.rnd(R); else if (w != "cold") { FILE* f = std::fopen(v[6], "rb"); int hd[2]{}; if (!f || std::fread(hd, 4, 2, f) != 2 || hd[1] != G.n || L % hd[0]) { std::fprintf(stderr, "bad config\n"); return 1; }
    const int l = hd[0]; std::vector<Id> q(4ll*l*l*l*l); if (std::fread(q.data(), sizeof(Id), q.size(), f) != q.size()) return 1; std::fclose(f); std::array<int, 4> x; for (std::int64_t s = 0; s < V; ++s) { lat.coords(s, x); std::int64_t y = 0; for (int i = 3; i >= 0; --i) y = y*l + x[i]%l; for (int m = 0; m < 4; ++m) h[4*s+m] = q[4*y+m]; } }
  std::vector<M3> mt(512*3); std::vector<Id> ids; for (int z = 0; z < 3; ++z) for (int i = 0; i < G.n0; ++i) { const Id a = Id(i+512*z); ids.push_back(a); for (int k = 0; k < 9; ++k) { mt[a].r[k] = G.el[a][k]; mt[a].i[k] = G.el[a][9+k]; } }
  double mx = -9; for (auto& x : O.H) { double t = x.r[0]+x.r[4]+x.r[8]; if (t < 2.9999) mx = std::max(mx, t); } const double safe = 3 - (3-mx)/4;
  auto cell = [&](const M3& m) { const double t = m.r[0]+m.r[4]+m.r[8]; if (t > safe) return true; for (auto& x : O.H) { double a = 0; for (int z = 0; z < 9; ++z) a += x.r[z]*m.r[z]+x.i[z]*m.i[z]; if (a > t + 1e-12) return false; } return true; };
  std::vector<M3> M(4*V, one()), U(4*V), Q(4*V); std::vector<double> e(4*V, 1.); for (std::int64_t l = 0; l < 4*V; ++l) Q[l] = U[l] = mt[h[l]];   // U = h, Q = h M
  auto nb = [&](std::int64_t s, int m, auto&& f) { for (int n = 0; n < 4; ++n) if (n != m) { const std::int64_t sm = lat.neighbor_fwd(s, m), sn = lat.neighbor_fwd(s, n), d = lat.neighbor_bwd(s, n), dm = lat.neighbor_fwd(d, m); f(4*sm+n, 4*sn+m, 4*s+n, 4*dm+n, 4*d+m, 4*d+n); } };

  auto stQ = [&](std::int64_t s, int m) { M3 S{}; nb(s, m, [&](auto a, auto b, auto c1, auto p, auto q, auto t) { add(S, Q[a]*dag(Q[c1]*Q[b])); add(S, dag(Q[q]*Q[p])*Q[t]); }); return S; };
  const int nh = int(ids.size()); std::vector<double> pr(nh), ew(nh); double wd = 1.2/std::sqrt(kap*C2/4); long na = 0, nt = 0;
  auto prob = [&](const M3& MS) { double mxe = -1e30, z = 0; for (int i = 0; i < nh; ++i) { ew[i] = beta/3*retr(mt[ids[i]], MS); mxe = std::max(mxe, ew[i]); } for (int i = 0; i < nh; ++i) z += pr[i] = std::exp(ew[i]-mxe); for (double& x : pr) x /= z; };
  auto updM = [&](std::int64_t l, const M3& S) { const M3 A = S*U[l]; double f = beta/3*retr(M[l], A); for (int k = 0; k < 3; ++k) { const M3 y = reunit(small(R, wd)*M[l]); const double e1 = O.hop(y), f1 = beta/3*retr(y, A), d = 2*kap*(e1-e[l])+f1-f; ++nt; if ((d >= 0 || R() < std::exp(d)) && cell(y)) { M[l] = y; e[l] = e1; f = f1; ++na; } } Q[l] = U[l]*M[l]; };
  auto updh = [&](std::int64_t l, const M3& S) { prob(M[l]*S); double z = R(); int i = 0; while (i < nh-1 && z >= pr[i]) z -= pr[i++]; h[l] = ids[i]; U[l] = mt[h[l]]; Q[l] = U[l]*M[l]; };
  for (int t = 0; t < th; ++t) { for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) { const M3 S = stQ(s, m); updh(4*s+m, S); updM(4*s+m, S); } if (t % 10 == 9) { wd = std::min(2., wd*(na > .5*nt ? 1.1 : .9)); na = nt = 0; } }
  auto cross = [&](std::int64_t l, const M3& S) {   // U -> small U, also across the border between the cells of two elements (W is H invariant)
    for (int k = 0; k < 4; ++k) { const M3 y = reunit(small(R, k%2 ? wd : 2.5*wd)*Q[l]); const double e1 = O.hop(dag(U[l])*y), d = 2*kap*(e1-e[l])+beta/3*(retr(y, S)-retr(Q[l], S)); if (d < 0 && R() >= std::exp(d)) continue; double b = -9; Id bi = 0; for (Id a : ids) { double t = 0; const M3& x = mt[a]; for (int z = 0; z < 9; ++z) t += x.r[z]*y.r[z]+x.i[z]*y.i[z]; if (t > b) { b = t; bi = a; } }
      h[l] = bi; U[l] = mt[bi]; M[l] = reunit(dag(U[l])*y); e[l] = e1; Q[l] = U[l]*M[l]; } };
  const auto h0 = h; const auto M0 = M, U0 = U, Q0 = Q; const auto e0 = e; const int mul = std::getenv("SH_MUL") ? atoi(std::getenv("SH_MUL")) : 1, NR = 4, sw[NR] = {40000, 20000, 6000*mul, 2000*mul}; double tot[NR]{}, slo[NR]{}, ent = 0; M3 rI = one(); for (int k = 0; k < 9; ++k) rI.r[k] *= r;
  for (int q = 0; q < ms; ++q) { const std::int64_t l0 = std::int64_t(R()*4*V); std::vector<std::vector<double>> P(NR+1, std::vector<double>(nh)); std::vector<int> sh(4*V, 99); sh[l0] = 0; std::vector<std::int64_t> set{l0}; std::size_t from = 0; std::size_t cnt[NR+1];
    auto grow = [&](int d) { const std::size_t end = set.size(); for (std::size_t i = from; i < end; ++i) nb(set[i]/4, int(set[i]%4), [&](auto a, auto b, auto c1, auto p, auto q1, auto t) { for (std::int64_t x : {std::int64_t(a), std::int64_t(b), std::int64_t(c1), std::int64_t(p), std::int64_t(q1), std::int64_t(t)}) if (sh[x] == 99) { sh[x] = d; set.push_back(x); } }); from = end; };
    for (int Rg = 0; Rg <= NR; ++Rg) { if (Rg && Rg < NR) grow(Rg); if (Rg == NR) { } cnt[Rg] = set.size();   // the last pass repeats the largest R with new random numbers: noise level
      h = h0; U = U0; M = M0; e = e0; for (std::int64_t l = 0; l < 4*V; ++l) if (sh[l] == 99) { Q[l] = U[l]*rI; } else Q[l] = Q0[l];
      const int n = sw[std::min(Rg, NR-1)]; for (int t = -n/5; t < n; ++t) for (std::int64_t l : set) { const M3 S = stQ(l/4, int(l%4)); if (l == l0) { updh(l, S); if (t >= 0) for (int i = 0; i < nh; ++i) P[Rg][i] += pr[i]/n; } updM(l, S); if (l == l0) for (int j = 0; j < 3; ++j) cross(l, S); } }
    std::vector<double> ref(nh); for (int i = 0; i < nh; ++i) ref[i] = (P[NR-1][i]+P[NR][i])/2; double H = 0; for (double x : ref) H -= x*std::log(x); ent += H/ms;
    std::printf("link %d entropy %.3f | KL, slope:", q, H); for (int Rg = 0; Rg < NR; ++Rg) { const std::vector<double>& y = Rg == NR-1 ? P[NR] : ref; double kl = 0, sx = 0, sy = 0, sxx = 0, sxy = 0; for (int i = 0; i < nh; ++i) { const double a = std::log(y[i]), b = std::log(P[Rg][i]), w = y[i]; kl += w*(a-b); sx += w*a; sy += w*b; sxx += w*a*a; sxy += w*a*b; } const double sl = (sxy-sx*sy)/(sxx-sx*sx); std::printf("  R%d(%zu) %.4f %.3f", Rg, cnt[Rg], kl, sl); tot[Rg] += kl/ms; slo[Rg] += sl/ms; } std::printf("\n"); std::fflush(stdout); }
  std::printf("MEAN %s kappa %g beta %g entropy %.3f of %.3f |", v[1], kap, beta, ent, std::log(double(nh))); for (int Rg = 0; Rg < NR; ++Rg) std::printf("  R%d KL %.4f slope %.3f", Rg, tot[Rg], slo[Rg]); std::printf("  (last: noise)\n"); }
