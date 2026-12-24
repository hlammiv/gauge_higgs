// Discrete-group simulation of the O(1/kappa) effective action of the orbit-locked Higgs model (docs/effective_H_action.md). Links are elements of H only.
//   S = b1 sum_p (1 - Re Tr P_p/N) - b2 sum_l |F_l|^2,   F_l^a = sum_{6 p containing l} (1/N) Im Tr(T_a P_{p,l}),  P_{p,l} = plaquette product starting with link l
//   b1 = beta (1 - C_F dG/(kappa C2)),   b2 = beta^2 dG/(4 kappa C2).   kappa = inf: pure H Wilson theory.
// Update: h from the exact heatbath of the b1 term, accepted with exp(b2 dX); the forces F_l are stored and updated (one link change touches 19 of them).
//   heff <2T|2O|2I|S108|S216|S648|S1080> <L> <kappa|inf> <beta> <hot|cold> <therm> <meas> <seed>
// Environment: HE_B1, HE_B2 override the couplings; HE_METRO=1 proposes uniform elements instead (slow; test of the update).
// Output per site: a = 6(1 - plaq), x = sum_l |F_l|^2/V, dSdbeta at fixed kappa, dSdeps with eps = 1/kappa at fixed beta (dF/deps: free energy from the pure group),
//   poly = |volume average of the Polyakov loop|/N, averaged over directions. Errors include the autocorrelation.
// Truncated action: at large beta or small kappa the b2 term (~ beta^2) wins over b1 and the trivial vacuum is not the ground state any more. Do not integrate in beta to a large beta0;
//   start from the pure group and raise eps instead.
#include "core/geometry.hpp"
#include "measure/observables.hpp"
#include "orbit/xoshiro.hpp"
#include "rep/finite_subgroups.hpp"
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
using namespace gh;
using Id = std::uint16_t;

template <int N> struct Tables {                                   // group as numbers: products, inverses, traces, force vectors
  static constexpr int dG = N*N - 1;
  int n; std::vector<Id> mul, inv; std::vector<double> tr; std::vector<std::array<double, 8>> s;   // tr = Re Tr/N, s_a = Im Tr(T_a h)/N
  std::vector<std::array<Complex, N*N>> el; std::vector<float> flat;                               // flat: h as 2N^2 blocks of n numbers, for Re Tr(h S)
  Id operator()(Id a, Id b) const { return mul[std::size_t(a)*n + b]; }
  explicit Tables(const std::vector<Cmat<N>>& gens, int order) {
    const auto G = close_group<N>(gens); n = int(G.size()); if (n != order) throw std::runtime_error("group order");
    for (auto& g : G) { std::array<Complex, N*N> m; for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) m[N*i+j] = g(i, j); el.push_back(m); }
    auto same = [&](const std::array<Complex, N*N>& a, const std::array<Complex, N*N>& b) { double d = 0; for (int k = 0; k < N*N; ++k) d += std::norm(a[k]-b[k]); return d < 1e-6; };
    for (int i = 0; i < n; ++i) { std::array<Complex, N*N> e{}; for (int k = 0; k < N; ++k) e[(N+1)*k] = 1; if (same(el[i], e)) std::swap(el[0], el[i]); }   // identity = 0
    // lookup by a random linear hash, checked with same()
    auto hash = [&](const std::array<Complex, N*N>& m) { double h = 0; for (int k = 0; k < N*N; ++k) h += std::sin(1.3*k+.7)*m[k].real() + std::cos(2.1*k+.4)*m[k].imag(); return h; };
    std::vector<std::pair<double, int>> hs; for (int i = 0; i < n; ++i) hs.push_back({hash(el[i]), i}); std::sort(hs.begin(), hs.end());
    auto find = [&](const std::array<Complex, N*N>& m) { const double h = hash(m);
      for (auto it = std::lower_bound(hs.begin(), hs.end(), std::make_pair(h-1e-6, -1)); it != hs.end() && it->first < h+1e-6; ++it) if (same(el[it->second], m)) return it->second;
      throw std::runtime_error("product not in group"); };
    mul.resize(std::size_t(n)*n); inv.resize(n);
    for (int a = 0; a < n; ++a) for (int b = 0; b < n; ++b) { std::array<Complex, N*N> c{}; for (int i = 0; i < N; ++i) for (int k = 0; k < N; ++k) for (int j = 0; j < N; ++j) c[N*i+j] += el[a][N*i+k]*el[b][N*k+j];
      const int q = find(c); mul[std::size_t(a)*n+b] = Id(q); if (!q) inv[a] = Id(b); }
    std::vector<std::array<Complex, N*N>> T;                       // Tr(T_a T_b) = delta/2
    for (int i = 0; i < N; ++i) for (int j = i+1; j < N; ++j) { std::array<Complex, N*N> t{}; t[N*i+j] = t[N*j+i] = .5; T.push_back(t); t[N*i+j] = Complex(0, -.5); t[N*j+i] = Complex(0, .5); T.push_back(t); }
    for (int d = 1; d < N; ++d) { std::array<Complex, N*N> t{}; const double z = 1/std::sqrt(2.*d*(d+1)); for (int i = 0; i < d; ++i) t[(N+1)*i] = z; t[(N+1)*d] = -d*z; T.push_back(t); }
    flat.resize(std::size_t(2*N*N)*n);
    for (int a = 0; a < n; ++a) { double t = 0; for (int i = 0; i < N; ++i) t += el[a][(N+1)*i].real(); tr.push_back(t/N); std::array<double, 8> v{};
      for (int q = 0; q < dG; ++q) { Complex z = 0; for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) z += T[q][N*i+j]*el[a][N*j+i]; v[q] = z.imag()/N; } s.push_back(v);
      for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) { flat[std::size_t(N*i+j)*n+a] = float(el[a][N*j+i].real()); flat[std::size_t(N*N+N*i+j)*n+a] = float(-el[a][N*j+i].imag()); } } }   // sum = Re Tr(h S)
};

template <int N> int simulate(const char* name, const std::vector<Cmat<N>>& gens, int order, double C2, char** v) {
  using Vec = std::array<double, 8>;
  const Tables<N> G(gens, order); constexpr int dG = N*N-1; const int L = atoi(v[2]), th = atoi(v[6]), ms = atoi(v[7]); const double kap = atof(v[3]), beta = atof(v[4]); Xo R(strtoull(v[8], 0, 10));
  if (L < 3) { std::fprintf(stderr, "L >= 3 needed (each link once per plaquette neighbourhood)\n"); return 1; }
  const double c0 = (N*N-1.)/(2*N)*dG/C2, g0 = dG/(4*C2), eps = 1/kap; const char *e1 = std::getenv("HE_B1"), *e2 = std::getenv("HE_B2");
  const double b1 = e1 ? atof(e1) : beta*(1-c0*eps), b2 = e2 ? atof(e2) : beta*beta*g0*eps; const bool met = std::getenv("HE_METRO");
  Lattice<4> lat({L, L, L, L}); const std::int64_t V = lat.vol; std::vector<Id> U(4*V, 0); std::vector<Vec> F(4*V);
  if (!strcmp(v[5], "hot")) for (auto& u : U) u = Id(R()*G.n); else if (strcmp(v[5], "cold")) { std::fprintf(stderr, "start: hot or cold\n"); return 1; }
  auto fw = [&](std::int64_t s, int m) { return lat.neighbor_fwd(s, m); };
  // plaquette (s; m, n): P = a b c^-1 d^-1, a = U_m(s), b = U_n(s+m), c = U_m(s+n), d = U_n(s). Force of a: s(P); b: s(a^-1 P a); c: -s(d^-1 P d); d: -s(P)
  struct Pl { std::int64_t l[4]; };
  auto links = [&](std::int64_t s, int m, int n) { return Pl{{4*s+m, 4*fw(s, m)+n, 4*fw(s, n)+m, 4*s+n}}; };
  auto prod = [&](const Id* q) { return G(G(q[0], q[1]), G.inv[G(q[3], q[2])]); };
  auto put = [&](const Id* q, double sg, Vec* f) { const Id P = prod(q), pa = G(G(G.inv[q[0]], P), q[0]), pd = G(G(G.inv[q[3]], P), q[3]);
    for (int k = 0; k < dG; ++k) { f[0][k] += sg*G.s[P][k]; f[1][k] += sg*G.s[pa][k]; f[2][k] -= sg*G.s[pd][k]; f[3][k] -= sg*G.s[P][k]; } return G.tr[P]; };
  auto full = [&](std::vector<Vec>& f, double& A, double& X) { for (auto& q : f) q = Vec{}; A = X = 0;
    for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) for (int n = m+1; n < 4; ++n) { const Pl p = links(s, m, n); Id q[4]; Vec t[4]{}; for (int i = 0; i < 4; ++i) q[i] = U[p.l[i]];
      A += 1 - put(q, 1, t); for (int i = 0; i < 4; ++i) for (int k = 0; k < dG; ++k) f[p.l[i]][k] += t[i][k]; }
    for (auto& q : f) for (int k = 0; k < dG; ++k) X += q[k]*q[k]; };
  double A, X; full(F, A, X); long na = 0, nt = 0; std::vector<float> w(G.n); std::vector<double> cum(G.n);
  auto sweep = [&] {
    for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) {
      const std::int64_t l = 4*s+m; Pl p[6]; int pos[6], np = 0;
      for (int n = 0; n < 4; ++n) if (n != m) { const std::int64_t d = lat.neighbor_bwd(s, n);
        p[np] = m < n ? links(s, m, n) : links(s, n, m); pos[np++] = m < n ? 0 : 3; p[np] = m < n ? links(d, m, n) : links(d, n, m); pos[np++] = m < n ? 2 : 1; }
      Id q[6][4]; for (int i = 0; i < 6; ++i) for (int j = 0; j < 4; ++j) q[i][j] = U[p[i].l[j]];
      const Id u = U[l]; Id h;
      if (met) h = Id(R()*G.n);
      else {                                                       // Re Tr(h S), S = sum of staples: closed with the link removed
        float S[2*N*N]{}; for (int i = 0; i < 6; ++i) { const Id* a = q[i]; Id t;
          if (pos[i] == 0) t = G(a[1], G.inv[G(a[3], a[2])]); else if (pos[i] == 1) t = G(G.inv[G(a[3], a[2])], a[0]);
          else if (pos[i] == 2) t = G(G.inv[G(a[0], a[1])], a[3]); else t = G(a[2], G.inv[G(a[0], a[1])]);   // c, d: from P^-1 = d c b^-1 a^-1
          for (int k = 0; k < N*N; ++k) { S[k] += float(G.el[t][k].real()); S[N*N+k] += float(G.el[t][k].imag()); } }
        std::fill(w.begin(), w.end(), 0.f); for (int k = 0; k < 2*N*N; ++k) { const float z = S[k]*float(b1/N); const float* f = &G.flat[std::size_t(k)*G.n]; for (int i = 0; i < G.n; ++i) w[i] += z*f[i]; }
        float mx = w[0]; for (int i = 1; i < G.n; ++i) mx = std::max(mx, w[i]); double c = 0; for (int i = 0; i < G.n; ++i) cum[i] = c += std::exp(double(w[i]-mx));
        h = Id(std::min<std::ptrdiff_t>(G.n-1, std::lower_bound(cum.begin(), cum.end(), R()*c) - cum.begin())); }
      if (h == u) { ++na; ++nt; continue; }
      Vec self{}, df[6][4]{}; double dA = 0, dX = 0;
      for (int i = 0; i < 6; ++i) { Id z[4] = {q[i][0], q[i][1], q[i][2], q[i][3]}; dA += put(z, -1, df[i]); z[pos[i]] = h; dA -= put(z, 1, df[i]); for (int k = 0; k < dG; ++k) self[k] += df[i][pos[i]][k]; }
      auto sq = [&](const Vec& f, const Vec& d) { double t = 0; for (int k = 0; k < dG; ++k) t += d[k]*(2*f[k]+d[k]); return t; };
      dX = sq(F[l], self); for (int i = 0; i < 6; ++i) for (int j = 0; j < 4; ++j) if (j != pos[i]) dX += sq(F[p[i].l[j]], df[i][j]);
      const double e = b2*dX - (met ? b1*dA : 0); ++nt; if (e < 0 && R() >= std::exp(e)) continue;
      ++na; U[l] = h; A += dA; X += dX; for (int k = 0; k < dG; ++k) F[l][k] += self[k];
      for (int i = 0; i < 6; ++i) for (int j = 0; j < 4; ++j) if (j != pos[i]) for (int k = 0; k < dG; ++k) F[p[i].l[j]][k] += df[i][j][k]; } };
  double drift = 0; auto refresh = [&] { const double a = A, x = X; full(F, A, X); drift = std::max({drift, std::abs(a-A), std::abs(x-X)}); };
  auto poly = [&] { double t = 0; for (int m = 0; m < 4; ++m) { Complex z = 0; for (std::int64_t s = 0; s < V; ++s) { std::int64_t y = s; Id g = 0; for (int i = 0; i < L; ++i) { g = G(g, U[4*y+m]); y = fw(y, m); }
      for (int i = 0; i < N; ++i) z += G.el[g][(N+1)*i]; } t += std::abs(z)/(4.*N*V); } return t; };
  // HE_LOOPS=n: Wilson loops W(r,t) of the h links, r,t <= 3, every n sweeps; 10 block means printed. Not the loops of the original U (perimeter factor and O(1/kappa) insertions missing).
  const int nl = std::getenv("HE_LOOPS") ? atoi(std::getenv("HE_LOOPS")) : 0; double wb[10][3][3]{}; int wn[10]{};
  auto loops = [&](int blk) { std::vector<Id> ln[3]; for (int r = 0; r < 3; ++r) { ln[r].resize(4*V); for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) { std::int64_t y = s; for (int i = 0; i < r; ++i) y = fw(y, m); ln[r][4*s+m] = r ? G(ln[r-1][4*s+m], U[4*y+m]) : U[4*s+m]; } }
    for (int r = 0; r < 3; ++r) for (int q = 0; q < 3; ++q) { double t = 0; for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) for (int n = 0; n < 4; ++n) if (n != m) { std::int64_t x = s, y = s; for (int i = 0; i <= r; ++i) x = fw(x, m); for (int i = 0; i <= q; ++i) y = fw(y, n);
        t += G.tr[G(G(ln[r][4*s+m], ln[q][4*x+n]), G.inv[G(ln[q][4*s+n], ln[r][4*y+m])])]; } wb[blk][r][q] += t/(12.*V); } ++wn[blk]; };
  const auto t0 = std::chrono::steady_clock::now(); for (int t = 0; t < th; ++t) { sweep(); if (t % 50 == 49) refresh(); } na = nt = 0;
  Stats sa, sx, sb, se, sp;
  for (int t = 0; t < ms; ++t) { sweep(); if (t % 50 == 49) refresh(); const double a = A/V, x = X/V; sa.add(a); sx.add(x); sb.add((1-c0*eps)*a - 2*beta*g0*eps*x); se.add(-beta*c0*a - beta*beta*g0*x); if (t % 5 == 0) sp.add(poly()); if (nl && t % nl == 0) loops(int(10L*t/ms)); }
  const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
  std::printf("# heff group=%s L=%d kappa=%g beta=%.8g start=%s therm=%d meas=%d seed=%s b1=%.10g b2=%.10g update=%s\n", name, L, kap, beta, v[5], th, ms, v[8], b1, b2, met ? "metropolis" : "heatbath");
  std::printf("# a err tau | x err | dSdbeta err | dSdeps err | poly err | acceptance drift ms/sweep\n");
  std::printf("%.6f %.6f %.1f  %.6f %.6f  %.6f %.6f  %.6f %.6f  %.5f %.5f  %.3f %.1e %.2f\n", sa.mean(), sa.tau_error(), sa.tau_int(), sx.mean(), sx.tau_error(), sb.mean(), sb.tau_error(), se.mean(), se.tau_error(), sp.mean(), sp.tau_error(), double(na)/nt, drift, 1e3*sec/(th+ms));
  if (nl) for (int b = 0; b < 10; ++b) { std::printf("LOOP %d", b); for (int r = 0; r < 3; ++r) for (int q = 0; q < 3; ++q) std::printf(" %.8f", wb[b][r][q]/std::max(1, wn[b])); std::printf("\n"); }
  return 0; }

int main(int c, char** v) {
  if (c < 9) { std::fprintf(stderr, "usage: %s 2T|2O|2I|S108|S216|S648|S1080 L kappa beta hot|cold therm meas seed\n", v[0]); return 1; }
  const std::string g = v[1];
  if (g == "2T") return simulate<2>(v[1], gens_2T(), 24, 12, v);
  if (g == "2O") return simulate<2>(v[1], gens_2O(), 48, 20, v);
  if (g == "2I") return simulate<2>(v[1], gens_2I(), 120, 42, v);
  if (g == "S108") return simulate<3>(v[1], gens_Sigma108(), 108, 8, v);
  if (g == "S216") return simulate<3>(v[1], gens_Sigma216(), 216, 12, v);
  if (g == "S648") return simulate<3>(v[1], gens_Sigma648(), 648, 15, v);
  if (g == "S1080") return simulate<3>(v[1], gens_Sigma1080(), 1080, 18, v);
  std::fprintf(stderr, "unknown group %s\n", v[1]); return 1; }
