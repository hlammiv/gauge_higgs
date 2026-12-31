// heff2: heff.cpp plus the complete second order in 1/kappa (docs/note_inverse_kappa/order2.py; docs/stage47_order2.md).
//   HE_ORD=2: strict second order. HE_ORD=3: relaxed form, beta sum(1 - X(U')) + beta^2 v/2 |F|^2 with U' = exp(-i v beta F) h in place of the plaquette, |F|^2 and beta^3 terms (same through 1/kappa^2). HE_ORD=1: first order (= heff).
//   HE_ALPHA: relative 1/kappa correction of the link variance <w^2>. HE_BP: plaquette coupling of the heatbath proposal (default b1). HE_CHECK=1: prints the action parts of the start configuration and stops.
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
#include <algorithm>
#include <bit>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
using namespace gh;
using Id = std::uint16_t;

// Element number = a + 512 z: a runs over one representative per centre coset (|H|/N <= 360 of them), z = 0..N-1 is the centre phase exp(2 pi i z/N).
// The product table is only (|H|/N)^2 and stays in the L2 cache (1080^2 did not: 6 times slower with all cores busy).
template <int N> struct Tables {
  static constexpr int dG = N*N - 1; using M = std::array<Complex, N*N>;
  int n, n0; std::vector<Id> mul, inv; std::array<Id, 3*N> md; std::vector<double> tr; std::vector<std::array<double, 8>> s; std::vector<std::array<double, 9>> co; std::vector<double> k2;   // tr = Re Tr/N, s_a = Im Tr(T_a h)/N
  std::vector<std::array<float, 2*N*N>> el; std::vector<Complex> trc; std::vector<float> fr, fi;                         // fr, fi: Re, Im Tr(a S) = sum_k f[k] S[k], k-blocks of n0 (padded to np0)
  int np0;
  Id operator()(Id a, Id b) const { const unsigned t = mul[std::size_t(a & 511)*n0 + (b & 511)] + (a & ~511u) + (b & ~511u); return Id((t & 511) | md[t >> 9]); }
  template <class Rng> Id rnd(Rng& R) const { const int i = std::min(n-1, int(R()*n)); return Id(i % n0 + 512*(i/n0)); }
  explicit Tables(const std::vector<Cmat<N>>& gens, int order) {
    const auto G = close_group<N>(gens); n = int(G.size()); n0 = n/N; if (n != order || n % N || n0 > 512) throw std::runtime_error("group order"); np0 = (n0+15)/16*16;
    std::vector<M> all; for (auto& g : G) { M m; for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) m[N*i+j] = g(i, j); all.push_back(m); }
    auto same = [&](const M& a, const M& b) { double d = 0; for (int k = 0; k < N*N; ++k) d += std::norm(a[k]-b[k]); return d < 1e-6; };
    Complex ph[N]; for (int z = 0; z < N; ++z) ph[z] = std::polar(1., 2*M_PI*z/N);
    auto times = [&](M m, Complex c) { for (auto& x : m) x *= c; return m; };
    M e{}; for (int k = 0; k < N; ++k) e[(N+1)*k] = 1; std::vector<M> rep{e}; std::vector<char> used(n);
    auto idx = [&](const M& m) { for (int i = 0; i < n; ++i) if (same(all[i], m)) return i; throw std::runtime_error("centre not in group"); };
    for (int z = 0; z < N; ++z) used[idx(times(e, ph[z]))] = 1;
    for (int i = 0; i < n; ++i) if (!used[i]) { rep.push_back(all[i]); for (int z = 0; z < N; ++z) used[idx(times(all[i], ph[z]))] = 1; } if ((int)rep.size() != n0) throw std::runtime_error("cosets");
    auto hash = [&](const M& m) { double h = 0; for (int k = 0; k < N*N; ++k) h += std::sin(1.3*k+.7)*m[k].real() + std::cos(2.1*k+.4)*m[k].imag(); return h; };
    std::vector<std::pair<double, int>> hs; for (int a = 0; a < n0; ++a) for (int z = 0; z < N; ++z) hs.push_back({hash(times(rep[a], ph[z])), a+512*z}); std::sort(hs.begin(), hs.end());
    auto find = [&](const M& m) { const double h = hash(m); for (auto it = std::lower_bound(hs.begin(), hs.end(), std::make_pair(h-1e-6, -1)); it != hs.end() && it->first < h+1e-6; ++it)
      if (same(times(rep[it->second & 511], ph[it->second >> 9]), m)) return it->second; throw std::runtime_error("product not in group"); };
    for (int i = 0; i < 3*N; ++i) md[i] = Id(512*(i % N));
    mul.resize(std::size_t(n0)*n0); inv.resize(512*N);
    for (int a = 0; a < n0; ++a) for (int b = 0; b < n0; ++b) { M c{}; for (int i = 0; i < N; ++i) for (int k = 0; k < N; ++k) for (int j = 0; j < N; ++j) c[N*i+j] += rep[a][N*i+k]*rep[b][N*k+j];
      const int q = find(c); mul[std::size_t(a)*n0+b] = Id(q); if (!(q & 511)) for (int z = 0; z < N; ++z) inv[a+512*z] = Id(b + 512*((2*N - z - (q >> 9)) % N)); }
    std::vector<M> T;                                              // Tr(T_a T_b) = delta/2
    for (int i = 0; i < N; ++i) for (int j = i+1; j < N; ++j) { M t{}; t[N*i+j] = t[N*j+i] = .5; T.push_back(t); t[N*i+j] = Complex(0, -.5); t[N*j+i] = Complex(0, .5); T.push_back(t); }
    for (int d = 1; d < N; ++d) { M t{}; const double z = 1/std::sqrt(2.*d*(d+1)); for (int i = 0; i < d; ++i) t[(N+1)*i] = z; t[(N+1)*d] = -d*z; T.push_back(t); }
    tr.resize(512*N); trc.resize(512*N); s.resize(512*N); co.resize(512*N); k2.resize(512*N); el.resize(512*N); fr.assign(std::size_t(2*N*N)*np0, 0.f); fi = fr;
    for (int a = 0; a < n0; ++a) for (int z = 0; z < N; ++z) { const M m = times(rep[a], ph[z]); const int h = a+512*z; Complex t = 0; for (int i = 0; i < N; ++i) t += m[(N+1)*i]; trc[h] = t; tr[h] = t.real()/N;
      for (int q = 0; q < dG; ++q) { Complex x = 0; for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) x += T[q][N*i+j]*m[N*j+i]; s[h][q] = x.imag()/N; co[h][q] = x.real()/N; }
      { co[h][8] = t.real()/N; Complex t2 = 0; for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) t2 += m[N*i+j]*m[N*j+i];   // k2 = sum_ab (Re Tr(T_a A T_b B)/N)^2, AB = h
        k2[h] = .5*(.5*(dG/2. - .5 + std::norm(t)/(2.*N*N)) + .25*(t*t*(1+1./(N*N)) - 2.*t2/double(N)).real())/(N*N); }
      for (int k = 0; k < N*N; ++k) { el[h][k] = float(m[k].real()); el[h][N*N+k] = float(m[k].imag()); }
      if (!z) for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) { const std::size_t k = N*i+j; const Complex x = m[N*j+i]; fr[k*np0+a] = float(x.real()); fr[(k+N*N)*np0+a] = float(-x.imag()); fi[k*np0+a] = float(x.imag()); fi[(k+N*N)*np0+a] = float(x.real()); } } }
};
inline float fexp(float x) { x = std::max(x, -87.f); const float t = std::floor(x*1.44269504f + .5f), r = (x - t*.693359375f) + t*2.12194440e-4f;   // relative error ~ 1e-7
  const float p = 1.f + r*(1.f + r*(.5f + r*(.166666671f + r*(.0416664853f + r*(.00833336077f + r*.00139304355f)))));
  return p*std::bit_cast<float>((std::int32_t(t) + 127) << 23); }

template <int N> struct Mt { float r[N*N], i[N*N]; };
template <int N> inline Mt<N> mm(const Mt<N>& a, const Mt<N>& b) { Mt<N> c; for (int i = 0; i < N; ++i) { float x[N]{}, y[N]{}; for (int k = 0; k < N; ++k) { const float p = a.r[N*i+k], q = a.i[N*i+k]; for (int j = 0; j < N; ++j) { x[j] += p*b.r[N*k+j] - q*b.i[N*k+j]; y[j] += p*b.i[N*k+j] + q*b.r[N*k+j]; } } for (int j = 0; j < N; ++j) { c.r[N*i+j] = x[j]; c.i[N*i+j] = y[j]; } } return c; }
template <int N> inline Mt<N> add(const Mt<N>& a, const Mt<N>& b, float f = 1) { Mt<N> c; for (int k = 0; k < N*N; ++k) { c.r[k] = a.r[k] + f*b.r[k]; c.i[k] = a.i[k] + f*b.i[k]; } return c; }
template <int N> inline double rtd(const Mt<N>& a, const Mt<N>& b) { double t = 0; for (int k = 0; k < N*N; ++k) t += double(a.r[k])*b.r[k] + double(a.i[k])*b.i[k]; return t/N; }   // Re Tr(a b^+)/N
template <int N> int n_order(const Tables<N>& G) { return G.n; }
template <int N> int simulate(const char* name, const std::vector<Cmat<N>>& gens, int order, double C2, char** v) {
  using Vec = std::array<double, 8>;
  const Tables<N> G(gens, order); constexpr int dG = N*N-1; const int L = atoi(v[2]), th = atoi(v[6]), ms = atoi(v[7]); const double kap = atof(v[3]), beta = atof(v[4]); Xo R(strtoull(v[8], 0, 10));
  if (L < 3) { std::fprintf(stderr, "L >= 3 needed (each link once per plaquette neighbourhood)\n"); return 1; }
  const double c0 = (N*N-1.)/(2*N)*dG/C2, g0 = dG/(4*C2), eps = 1/kap; const char *e1 = std::getenv("HE_B1"), *e2 = std::getenv("HE_B2");
  double b1 = e1 ? atof(e1) : beta*(1-c0*eps), b2 = e2 ? atof(e2) : beta*beta*g0*eps; const double B1 = b1, B2 = b2; const bool met = std::getenv("HE_METRO");
  Lattice<4> lat({L, L, L, L}); const std::int64_t V = lat.vol; std::vector<Id> U(4*V, 0); std::vector<Vec> F(4*V);
  // start: hot | cold | <saved file> | half:<A>:<B> with A, B each hot, cold or a file: A for x0 < L/2, B for the rest. A saved lattice whose size divides L is repeated periodically. HE_SAVE=<file> writes the last configuration.
  auto fill = [&](const std::string& w, int lo, int hi) { std::vector<Id> c; int l = 0;
    if (w != "hot" && w != "cold") { FILE* f = std::fopen(w.c_str(), "rb"); int hd[2]{}; if (!f || std::fread(hd, sizeof(int), 2, f) != 2 || hd[1] != n_order(G) || hd[0] < 1 || L % hd[0]) { std::fprintf(stderr, "cannot use start %s\n", w.c_str()); if (f) std::fclose(f); return false; }
      l = hd[0]; c.resize(4ll*l*l*l*l); const bool ok = std::fread(c.data(), sizeof(Id), c.size(), f) == c.size(); std::fclose(f); if (!ok) { std::fprintf(stderr, "short file %s\n", w.c_str()); return false; } }
    std::array<int, 4> x; for (std::int64_t s = 0; s < V; ++s) { lat.coords(s, x); if (x[0] < lo || x[0] >= hi) continue; std::int64_t y = 0; if (l) for (int i = 3; i >= 0; --i) y = y*l + x[i] % l;
      for (int m = 0; m < 4; ++m) U[4*s+m] = l ? c[4*y+m] : w == "hot" ? G.rnd(R) : Id(0); } return true; };
  { const std::string w = v[5]; if (w.rfind("half:", 0) == 0) { const auto k = w.find(':', 5); if (k == std::string::npos || !fill(w.substr(5, k-5), 0, L/2) || !fill(w.substr(k+1), L/2, L)) return 1; } else if (!fill(w, 0, L)) return 1; }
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
  // --- second order ---
  using MT = Mt<N>; const int ord = std::getenv("HE_ORD") ? atoi(std::getenv("HE_ORD")) : 1; const double al = std::getenv("HE_ALPHA") ? atof(std::getenv("HE_ALPHA")) : 0, CF = (N*N-1.)/(2*N), v1 = dG/(2*C2), vv = v1*eps;
  const double r1 = -CF*v1/2, r2 = -CF*v1*al/2 + v1*v1*(3*CF*CF-CF*N/2)/24, d1 = beta*(4*r2+6*r1*r1)*eps*eps, d2 = beta*beta*vv/2*(al - v1*(4*CF-N/6.))*eps, d3 = beta*beta*vv*vv/4, d4 = beta*beta*beta*vv*vv;   // S += -d1 X - d2 F^2 - d3 Tr Mh^2 + d4 S2hat[F]
  if (ord > 1 && !std::getenv("HE_ALPHA")) { std::fprintf(stderr, "HE_ALPHA needed\n"); return 1; }
  std::vector<std::array<double, 9>> H(ord > 1 ? 4*V : 0); std::vector<std::array<MT, 3>> Sm(ord > 1 ? 4*V : 0); std::vector<double> pv(ord > 1 ? 6*V : 0);   // sums of Re Tr(T_a P)/N and Re Tr P/N per link; links and their changes; plaquette parts
  std::vector<MT> T8(8); { int q = 0; for (int i = 0; i < N; ++i) for (int j = i+1; j < N; ++j) { MT t{}; t.r[N*i+j] = t.r[N*j+i] = .5f; T8[q++] = t; t = MT{}; t.i[N*i+j] = -.5f; t.i[N*j+i] = .5f; T8[q++] = t; } for (int d = 1; d < N; ++d) { MT t{}; const float z = float(1/std::sqrt(2.*d*(d+1))); for (int i = 0; i < d; ++i) t.r[(N+1)*i] = z; t.r[(N+1)*d] = -d*z; T8[q++] = t; } }
  auto dia = [&](const std::array<double, 9>& x) { double q = 0; for (int k = 0; k < dG; ++k) q += x[k]*x[k]; return dG*x[8]*x[8]/(4.*N*N) + (N*N-4.)/(4*N)*q; };   // sum_ab of the squared diagonal block
  auto smear = [&](Id u, const Vec& f) { std::array<MT, 3> o; MT h, w{}; for (int k = 0; k < N*N; ++k) { h.r[k] = G.el[u][k]; h.i[k] = G.el[u][N*N+k]; } const float c = ord == 3 ? float(-vv*beta) : 1.f;
    for (int q = 0; q < dG; ++q) for (int k = 0; k < N*N; ++k) { w.r[k] -= c*float(f[q])*T8[q].i[k]; w.i[k] += c*float(f[q])*T8[q].r[k]; }   // w = i c f.T
    o[0] = h; if (ord == 2) { o[1] = mm(w, h); o[2] = mm(w, o[1]); for (int k = 0; k < N*N; ++k) { o[2].r[k] *= .5f; o[2].i[k] *= .5f; } }
    else { MT t = h; for (int k = 0; k < N*N; ++k) { w.r[k] *= .25f; w.i[k] *= .25f; } for (int z = 0; z < 4; ++z) { MT e = t; for (int n = 1; n <= 7; ++n) { t = mm(w, t); for (int k = 0; k < N*N; ++k) { t.r[k] /= n; t.i[k] /= n; } e = add(e, t); } t = e; } o[0] = t; }
    return o; };
  auto pval = [&](const std::array<MT, 3>& a, const std::array<MT, 3>& b, const std::array<MT, 3>& c, const std::array<MT, 3>& d) {   // a b (d c)^+
    if (ord == 3) return 1 - rtd(mm(a[0], b[0]), mm(d[0], c[0]));
    const MT x0 = mm(a[0], b[0]), y0 = mm(d[0], c[0]), x1 = add(mm(a[0], b[1]), mm(a[1], b[0])), y1 = add(mm(d[0], c[1]), mm(d[1], c[0])), x2 = add(add(mm(a[0], b[2]), mm(a[2], b[0])), mm(a[1], b[1])), y2 = add(add(mm(d[0], c[2]), mm(d[2], c[0])), mm(d[1], c[1]));
    return -(rtd(x0, y2) + rtd(x1, y1) + rtd(x2, y0)); };
  int pix[4][4]{}; { int q = 0; for (int m = 0; m < 4; ++m) for (int n = m+1; n < 4; ++n) pix[m][n] = q++; }
  struct Q2 { double t, d; };                                      // t: tree part (S2hat[F] or sum(1 - X(U'))), d: Tr Mh^2
  auto plink = [&](std::int64_t P) { static const int M[6] = {0,0,0,1,1,2}, W[6] = {1,2,3,2,3,3}; return links(P/6, M[P%6], W[P%6]); };
  auto full2 = [&] { Q2 q{0, 0}; if (ord < 2) return q; for (auto& x : H) x = {};
    for (std::int64_t P = 0; P < 6*V; ++P) { const Pl p = plink(P); Id z[4]; for (int i = 0; i < 4; ++i) z[i] = U[p.l[i]]; const Id g = prod(z), pa = G(G(G.inv[z[0]], g), z[0]), pd = G(G(G.inv[z[3]], g), z[3]); const Id e[4] = {g, pa, pd, g}; for (int i = 0; i < 4; ++i) for (int k = 0; k < 9; ++k) H[p.l[i]][k] += G.co[e[i]][k]; q.d += 12*G.k2[g]; }
    for (std::int64_t l = 0; l < 4*V; ++l) { q.d += dia(H[l]); Sm[l] = smear(U[l], F[l]); }
    for (std::int64_t P = 0; P < 6*V; ++P) { const Pl p = plink(P); pv[P] = pval(Sm[p.l[0]], Sm[p.l[1]], Sm[p.l[2]], Sm[p.l[3]]); q.t += pv[P]; } return q; };
  auto total = [&](double a, double x, Q2 q) { const double n = 6.*V - a;   // n = sum of X_p
    return ord == 1 ? b1*a - b2*x : -(d1 + 4*beta*r1*eps)*n - d2*x - d3*q.d + (ord == 2 ? beta*a - beta*beta*vv/2*x + d4*q.t : beta*q.t + beta*beta*vv/2*x); };
  const double sA = ord == 1 ? b1 : d1 + 4*beta*r1*eps + (ord == 2 ? beta : 0), sX = ord == 1 ? -b2 : -d2 + (ord == 2 ? -1 : 1)*beta*beta*vv/2, sT = ord == 2 ? d4 : beta, sD = -d3;   // S = sA A + sX X + sT t + sD d + const
  const double fs = std::getenv("HE_LAM") ? atof(std::getenv("HE_LAM")) : 1;   // HE_LAM: the whole action times this factor (HE_ORD > 1); dF/dlam = <S>
  const double bp = std::getenv("HE_BP") ? atof(std::getenv("HE_BP")) : (ord > 1 ? fs : 1)*b1; Stats sS; std::vector<int> st4(6*V, 0), st5(4*V, -1); int stamp = 0;
  double A, X; full(F, A, X); Q2 Q = full2();
  if (const char* w = std::getenv("HE_DUMP")) { FILE* f = std::fopen(w, "wb"); std::array<int, 4> x; std::vector<float> o(4*V*2*N*N); for (std::int64_t s = 0; s < V; ++s) { lat.coords(s, x); std::int64_t y = 0; for (int i = 3; i >= 0; --i) y = y*L + x[i]; for (int m = 0; m < 4; ++m) for (int k = 0; k < 2*N*N; ++k) o[(4*y+m)*2*N*N+k] = G.el[U[4*s+m]][k]; } std::fwrite(o.data(), 4, o.size(), f); std::fclose(f); }
  if (std::getenv("HE_CHECK")) { std::printf("CHECK A %.8f X %.8f tree %.8f TrM2 %.8f S-S0 %.8f d1 %.8g d2 %.8g d3 %.8g d4 %.8g\n", A, X, Q.t, Q.d, total(A, X, Q) - beta*(ord == 1 ? 0 : A) , d1, d2, d3, d4); } long na = 0, nt = 0; const int n0 = G.n0, P0 = G.np0; std::vector<float> re(P0), im(P0), w(N*P0);
  auto sweep = [&] {
    for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) {
      const std::int64_t l = 4*s+m; Pl p[6]; int pos[6], np = 0;
      for (int n = 0; n < 4; ++n) if (n != m) { const std::int64_t d = lat.neighbor_bwd(s, n);
        p[np] = m < n ? links(s, m, n) : links(s, n, m); pos[np++] = m < n ? 0 : 3; p[np] = m < n ? links(d, m, n) : links(d, n, m); pos[np++] = m < n ? 2 : 1; }
      Id q[6][4]; for (int i = 0; i < 6; ++i) for (int j = 0; j < 4; ++j) q[i][j] = U[p[i].l[j]];
      const Id u = U[l]; Id h;
      if (met) h = G.rnd(R);
      else {                                                       // Re Tr(h S), S = sum of staples: closed with the link removed
        float S[2*N*N]{}; for (int i = 0; i < 6; ++i) { const Id* a = q[i]; Id t;
          if (pos[i] == 0) t = G(a[1], G.inv[G(a[3], a[2])]); else if (pos[i] == 1) t = G(G.inv[G(a[3], a[2])], a[0]);
          else if (pos[i] == 2) t = G(G.inv[G(a[0], a[1])], a[3]); else t = G(a[2], G.inv[G(a[0], a[1])]);   // c, d: from P^-1 = d c b^-1 a^-1
          for (int k = 0; k < 2*N*N; ++k) S[k] += G.el[t][k]; }
        std::fill(re.begin(), re.end(), 0.f); std::fill(im.begin(), im.end(), 0.f);
        for (int k = 0; k < 2*N*N; ++k) { const float z = S[k]*float(bp/N); const float *f = &G.fr[std::size_t(k)*P0], *g = &G.fi[std::size_t(k)*P0]; float *x = re.data(), *y = im.data(); for (int i = 0; i < P0; ++i) { x[i] += z*f[i]; y[i] += z*g[i]; } }
        float mx = -1e30f; for (int z = 0; z < N; ++z) { const float c = float(std::cos(2*M_PI*z/N)), d = float(std::sin(2*M_PI*z/N)); float* q0 = &w[z*P0]; for (int i = 0; i < P0; ++i) q0[i] = c*re[i] - d*im[i];
          float l[8]; std::fill(l, l+8, -1e30f); for (int i = 0; i < n0/8*8; i += 8) for (int k = 0; k < 8; ++k) l[k] = l[k] > q0[i+k] ? l[k] : q0[i+k]; for (int i = n0/8*8; i < n0; ++i) mx = std::max(mx, q0[i]); for (float t : l) mx = std::max(mx, t); }
        double bs[3*32], c = 0; const int nb = P0/16; for (int z = 0; z < N; ++z) { float* q0 = &w[z*P0]; for (int i = 0; i < P0; ++i) q0[i] = fexp(q0[i]-mx); for (int i = n0; i < P0; ++i) q0[i] = 0;
          for (int b = 0; b < nb; ++b) { float l[8]{}; for (int i = 0; i < 16; i += 8) for (int k = 0; k < 8; ++k) l[k] += q0[16*b+i+k]; double t = 0; for (float y : l) t += y; bs[z*nb+b] = t; c += t; } }
        double r = R()*c; int b = 0; while (b < N*nb-1 && r >= bs[b]) r -= bs[b++]; int i = 0, last = 0; const float* q0 = &w[16*b]; for (; i < 16; ++i) if (q0[i] > 0) { last = i; if (r < q0[i]) break; r -= q0[i]; } if (i == 16) i = last;
        h = Id((b % nb)*16 + i + 512*(b/nb)); }
      if (h == u) { ++na; ++nt; continue; }
      Vec self{}, df[6][4]{}; double dA = 0, dX = 0;
      for (int i = 0; i < 6; ++i) { Id z[4] = {q[i][0], q[i][1], q[i][2], q[i][3]}; dA += put(z, -1, df[i]); z[pos[i]] = h; dA -= put(z, 1, df[i]); for (int k = 0; k < dG; ++k) self[k] += df[i][pos[i]][k]; }
      auto sq = [&](const Vec& f, const Vec& d) { double t = 0; for (int k = 0; k < dG; ++k) t += d[k]*(2*f[k]+d[k]); return t; };
      dX = sq(F[l], self); for (int i = 0; i < 6; ++i) for (int j = 0; j < 4; ++j) if (j != pos[i]) dX += sq(F[p[i].l[j]], df[i][j]);
      ++nt; std::int64_t cl[24], cp[150]; Vec nf[24]; std::array<double, 9> nh[24]; std::array<MT, 3> ns2[24]; double nv[150]; int nc = 0, npq = 0; Q2 dq{0, 0};
      if (ord > 1) { ++stamp; auto at = [&](std::int64_t k) { for (int i = 0; i < nc; ++i) if (cl[i] == k) return i; cl[nc] = k; nf[nc] = F[k]; nh[nc] = H[k]; return nc++; }; at(l); for (int k = 0; k < dG; ++k) nf[0][k] += self[k];
        for (int i = 0; i < 6; ++i) { Id z[4] = {q[i][0], q[i][1], q[i][2], q[i][3]}; for (int o = -1; o < 2; o += 2) { if (o > 0) z[pos[i]] = h; const Id g = prod(z), pa = G(G(G.inv[z[0]], g), z[0]), pd = G(G(G.inv[z[3]], g), z[3]); const Id e[4] = {g, pa, pd, g}; dq.d += o*12*G.k2[g];
            for (int j = 0; j < 4; ++j) { const int c = at(p[i].l[j]); for (int k = 0; k < 9; ++k) nh[c][k] += o*G.co[e[j]][k]; } }
          for (int j = 0; j < 4; ++j) if (j != pos[i]) { const int c = at(p[i].l[j]); for (int k = 0; k < dG; ++k) nf[c][k] += df[i][j][k]; } }
        for (int c = 0; c < nc; ++c) { dq.d += dia(nh[c]) - dia(H[cl[c]]); ns2[c] = smear(c ? U[cl[c]] : h, nf[c]); st5[cl[c]] = c; }
        for (int c = 0; c < nc; ++c) { const std::int64_t x = cl[c]/4; const int m2 = int(cl[c]%4); for (int n = 0; n < 4; ++n) if (n != m2) { const int k = m2 < n ? pix[m2][n] : pix[n][m2]; for (std::int64_t P : {6*x+k, 6*lat.neighbor_bwd(x, n)+k}) if (st4[P] != stamp) { st4[P] = stamp; const Pl w = plink(P);
              const std::array<MT, 3>* y[4]; for (int j = 0; j < 4; ++j) y[j] = st5[w.l[j]] >= 0 ? &ns2[st5[w.l[j]]] : &Sm[w.l[j]]; nv[npq] = pval(*y[0], *y[1], *y[2], *y[3]); dq.t += nv[npq] - pv[P]; cp[npq++] = P; } } }
        for (int c = 0; c < nc; ++c) st5[cl[c]] = -1; }
      const double e = ord == 1 ? b2*dX - (b1 - (met ? 0 : bp))*dA : -(fs*sA - (met ? 0 : bp))*dA - fs*(sX*dX + sT*dq.t + sD*dq.d); if (e < 0 && R() >= std::exp(e)) continue;
      for (int c = 0; c < nc; ++c) { H[cl[c]] = nh[c]; Sm[cl[c]] = ns2[c]; } for (int i = 0; i < npq; ++i) pv[cp[i]] = nv[i]; Q.t += dq.t; Q.d += dq.d;
      ++na; U[l] = h; A += dA; X += dX; for (int k = 0; k < dG; ++k) F[l][k] += self[k];
      for (int i = 0; i < 6; ++i) for (int j = 0; j < 4; ++j) if (j != pos[i]) for (int k = 0; k < dG; ++k) F[p[i].l[j]][k] += df[i][j][k]; } };
  double drift = 0; auto refresh = [&] { const double a = A, x = X; const Q2 q = Q; full(F, A, X); Q = full2(); drift = std::max({drift, std::abs(a-A), std::abs(x-X), 1e-3*std::abs(q.t-Q.t), 1e-3*std::abs(q.d-Q.d)}); };
  auto poly = [&] { double t = 0; for (int m = 0; m < 4; ++m) { Complex z = 0; for (std::int64_t s = 0; s < V; ++s) { std::int64_t y = s; Id g = 0; for (int i = 0; i < L; ++i) { g = G(g, U[4*y+m]); y = fw(y, m); }
      z += G.trc[g]; } t += std::abs(z)/(4.*N*V); } return t; };
  // HE_LOOPS=n: Wilson loops W(r,t) of the h links, r,t <= 3, every n sweeps; 10 block means printed. Not the loops of the original U (perimeter factor and O(1/kappa) insertions missing).
  const int nl = std::getenv("HE_LOOPS") ? atoi(std::getenv("HE_LOOPS")) : 0; double wb[10][3][3]{}; int wn[10]{};
  auto loops = [&](int blk) { std::vector<Id> ln[3]; for (int r = 0; r < 3; ++r) { ln[r].resize(4*V); for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) { std::int64_t y = s; for (int i = 0; i < r; ++i) y = fw(y, m); ln[r][4*s+m] = r ? G(ln[r-1][4*s+m], U[4*y+m]) : U[4*s+m]; } }
    for (int r = 0; r < 3; ++r) for (int q = 0; q < 3; ++q) { double t = 0; for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) for (int n = 0; n < 4; ++n) if (n != m) { std::int64_t x = s, y = s; for (int i = 0; i <= r; ++i) x = fw(x, m); for (int i = 0; i <= q; ++i) y = fw(y, n);
        t += G.tr[G(G(ln[r][4*s+m], ln[q][4*x+n]), G.inv[G(ln[q][4*s+n], ln[r][4*y+m])])]; } wb[blk][r][q] += t/(12.*V); } ++wn[blk]; };
  // HE_STAG=n: every n sweeps, structure factors of Re Tr P and Im Tr P (each of the 6 planes) at the 16 corner momenta (components 0 or pi), divided by the site variance: 1 = no pattern, ~V = staggered order. Bit m of k: momentum pi in direction m.
  const int ns = std::getenv("HE_STAG") ? atoi(std::getenv("HE_STAG")) : 0; double sf[2][2][16]{}; long nsf = 0;   // [Re, Im][average, maximum over the planes][k]
  auto stag = [&] { double pm[2][16]{}, mx[2][16]{}; for (int m = 0; m < 4; ++m) for (int n = m+1; n < 4; ++n) { double h[2][16]{}, q[2]{}; 
      for (std::int64_t s = 0; s < V; ++s) { const Pl p = links(s, m, n); Id g[4]; for (int i = 0; i < 4; ++i) g[i] = U[p.l[i]]; const Complex c = G.trc[prod(g)]; const double e[2] = {c.real()/N, c.imag()/N};
        std::array<int, 4> x; lat.coords(s, x); const int b = (x[0]&1) | (x[1]&1)<<1 | (x[2]&1)<<2 | (x[3]&1)<<3; for (int f = 0; f < 2; ++f) { h[f][b] += e[f]; q[f] += e[f]*e[f]; } }
      for (int f = 0; f < 2; ++f) { double z = 0; for (double y : h[f]) z += y; const double var = q[f]/V - z*z/V/V; for (int k = 0; k < 16; ++k) { double a = 0; for (int b = 0; b < 16; ++b) a += std::popcount(unsigned(b & k)) & 1 ? -h[f][b] : h[f][b]; if (!k) a = 0; a = a*a/V/std::max(var, 1e-12); pm[f][k] += a/6; mx[f][k] = std::max(mx[f][k], a); } } }
    for (int f = 0; f < 2; ++f) for (int k = 0; k < 16; ++k) { sf[f][0][k] += pm[f][k]; sf[f][1][k] += mx[f][k]; } ++nsf; };
  const int nts = std::getenv("HE_TS") ? atoi(std::getenv("HE_TS")) : 0; double a2 = 0, x2 = 0, ta = 0, tx = 0;   // HE_TS=n: history, means of a and x over n sweeps
  // HE_RAMP=<f0>:<f1>: cooling. Both couplings times a factor that goes geometrically from f0 to f1 during the therm sweeps; the measurement runs at f1.
  double f0 = 1, f1 = 1; if (ord > 1 && std::getenv("HE_RAMP")) { std::fprintf(stderr, "no HE_RAMP with HE_ORD\n"); return 1; } if (const char* r = std::getenv("HE_RAMP")) if (std::sscanf(r, "%lf:%lf", &f0, &f1) != 2 || f0 <= 0 || f1 <= 0) { std::fprintf(stderr, "HE_RAMP=f0:f1\n"); return 1; }
  const auto t0 = std::chrono::steady_clock::now(); for (int t = 0; t < th; ++t) { const double f = f0*std::pow(f1/f0, (t+1.)/th); b1 = B1*f; b2 = B2*f; sweep(); if (t % 50 == 49) refresh(); } na = nt = 0; b1 = B1*f1; b2 = B2*f1;
  Stats sa, sx, sb, se, sp;
  for (int t = 0; t < ms; ++t) { sweep(); if (t % 50 == 49) refresh(); const double a = A/V, x = X/V; sa.add(a); sx.add(x); sS.add(total(A, X, Q)/V); a2 += a*a; x2 += x*x; if (ns && t % ns == 0) stag(); if (nts) { ta += a/nts; tx += x/nts; if (t % nts == nts-1) { std::printf("TS %d %.4f %.4f\n", t+1, ta, tx); ta = tx = 0; } } sb.add((1-c0*eps)*a - 2*beta*g0*eps*x); se.add(-beta*c0*a - beta*beta*g0*x); if (t % 5 == 0) sp.add(poly()); if (nl && t % nl == 0) loops(int(10L*t/ms)); }
  const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
  if (std::getenv("HE_STRUCT")) {                                 // last configuration: mean 1 - Re Tr P/N per plane, histogram of Tr P, plane energy per time slice in each direction, |F|^2 per link direction
    std::vector<std::pair<Complex, long>> hg; double pl[6]{}, fd[4]{}; std::vector<double> sl(4*L); std::array<int, 4> x; int ip = 0;
    for (int m = 0; m < 4; ++m) for (int n = m+1; n < 4; ++n, ++ip) for (std::int64_t s = 0; s < V; ++s) { const Pl p = links(s, m, n); Id g[4]; for (int i = 0; i < 4; ++i) g[i] = U[p.l[i]]; const Complex c = G.trc[prod(g)]; const double e = 1 - c.real()/N; pl[ip] += e/V;
      lat.coords(s, x); for (int d = 0; d < 4; ++d) sl[d*L+x[d]] += e*L/(6.*V); auto it = std::find_if(hg.begin(), hg.end(), [&](auto& q) { return std::norm(q.first-c) < 1e-8; }); if (it == hg.end()) hg.push_back({c, 1}); else ++it->second; }
    for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) for (int k = 0; k < dG; ++k) fd[m] += F[4*s+m][k]*F[4*s+m][k]/V;
    std::printf("PLANES"); for (double e : pl) std::printf(" %.3f", e); std::printf("\nFORCE2"); for (double e : fd) std::printf(" %.3f", e); std::printf("\n");
    for (int d = 0; d < 4; ++d) { std::printf("SLICES %d", d); for (int t = 0; t < L; ++t) std::printf(" %.3f", sl[d*L+t]); std::printf("\n"); }
    std::sort(hg.begin(), hg.end(), [](auto& a, auto& b) { return a.second > b.second; }); std::printf("TRACES"); for (auto& q : hg) std::printf(" (%.3f%+.3fi):%.3f", q.first.real(), q.first.imag(), q.second/(6.*V)); std::printf("\n"); }
  if (const char* sv = std::getenv("HE_SAVE")) { std::vector<Id> c(4*V); std::array<int, 4> x; for (std::int64_t s = 0; s < V; ++s) { lat.coords(s, x); std::int64_t y = 0; for (int i = 3; i >= 0; --i) y = y*L + x[i]; for (int m = 0; m < 4; ++m) c[4*y+m] = U[4*s+m]; }
    const int hd[2] = {L, G.n}; FILE* f = std::fopen(sv, "wb"); if (!f || std::fwrite(hd, sizeof(int), 2, f) != 2 || std::fwrite(c.data(), sizeof(Id), c.size(), f) != c.size() || std::fclose(f)) { std::fprintf(stderr, "could not write %s\n", sv); return 1; } }
  std::printf("# heff group=%s L=%d kappa=%g beta=%.8g start=%s therm=%d meas=%d seed=%s b1=%.10g b2=%.10g update=%s\n", name, L, kap, beta, v[5], th, ms, v[8], b1, b2, met ? "metropolis" : "heatbath");
  std::printf("# ORD %d alpha %g parts per site: A %.5f X %.5f tree %.5f TrM2 %.5f S %.5f\n", ord, al, A/V, X/V, Q.t/V, Q.d/V, total(A, X, Q)/V);
  std::printf("ACTION %.8g %.8f %.8f %.1f\n", fs, sS.mean(), sS.tau_error(), sS.tau_int());
  std::printf("# a err tau | x err | dSdbeta err | dSdeps err | poly err | acceptance drift ms/sweep\n");
  std::printf("%.6f %.6f %.1f  %.6f %.6f  %.6f %.6f  %.6f %.6f  %.5f %.5f  %.3f %.1e %.2f\n", sa.mean(), sa.tau_error(), sa.tau_int(), sx.mean(), sx.tau_error(), sb.mean(), sb.tau_error(), se.mean(), se.tau_error(), sp.mean(), sp.tau_error(), double(na)/nt, drift, 1e3*sec/(th+ms));
  if (nl) for (int b = 0; b < 10; ++b) { std::printf("LOOP %d", b); for (int r = 0; r < 3; ++r) for (int q = 0; q < 3; ++q) std::printf(" %.8f", wb[b][r][q]/std::max(1, wn[b])); std::printf("\n"); }
  if (ns) { std::printf("SUSC %.6f %.6f\n", V*(a2/ms - sa.mean()*sa.mean()), V*(x2/ms - sx.mean()*sx.mean())); const char* nm[2] = {"RE", "IM"};
    for (int f = 0; f < 2; ++f) for (int j = 0; j < 2; ++j) { std::printf("STAG%s%s", nm[f], j ? "max" : "avg"); for (int k = 1; k < 16; ++k) std::printf(" %.3f", sf[f][j][k]/nsf); std::printf("\n"); } }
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
