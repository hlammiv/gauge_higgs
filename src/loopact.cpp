// Discrete-link action with loops up to six links (docs/stage29_tuned.md), all groups (2T, 2O, 2I: Tr/2, im = 0): exponent = sum over loops of shape k (0 plaquette, 1 rectangle, 2 chair, 3 parallelogram) and
// functions f (re, re^2, im^2, re^3, delta(loop = 1); re + i im = Tr/3) of c[k][f] f(loop), every loop once. h: heatbath of the linear part, accept step for the rest.
//   loopact <group> <L> <couplings: up to 20 numbers with commas, shape-major, missing = 0> <scale> <hot|cold|file> <therm> <meas> <seed>
// Environment as oneclu: OC_TS, OC_SAVE, OC_LOOPS. LA_RAMP=f0:f1 multiplies all couplings by a factor going from f0 to f1 during therm (cooling). LA_OPS=1: with OC_LOOPS=n, prints after every n-th sweep the 20 averages of the terms and the nine loops W(q,p) (for scripts/loop_opt.py).
// <L> can be LxT (e.g. 16x5): L^3 x T, time = direction 3; a saved lattice whose sides divide L and T is repeated periodically. OC_POLY=n: every n sweeps a line PL <Re P> <Im P> <E>, P = volume average of the time-like Polyakov loop / N, E = exponent of the weight at scale 1 (for reweighting in the scale; scripts/poly_fss.py).
// OC_TOR=n: every n sweeps correlators in direction 3 of spatially winding Polyakov loops at zero momentum, links smeared in SU(N) (APE, spatial staples, weight .5, OC_TORN=a,b,c steps, default 3,8,18);
// OC_GLB=1 (with OC_TOR): from the same smeared links also spatial loops 1x1, 1x2+2x1, 2x2 (Re Tr / N, zero momentum), channels 0++ (sum over the three planes) and 2++ (E: the two plane differences);
//   lines GLB <block> <t> <channel 0,1> and the 9 x 9 matrix, operator = 3*level + loop; GLO <block> and the 9 averages for the subtraction in 0++ (scripts/glueball.py).
//   lines TOR <block 0-19> <t> and the 3 x 3 matrix between smearing levels, block averages (scripts/torelon.py: string tension).
// OC_BR=kappa:beta:t: path from the Higgs theory (t = 0) to this action (t = 1), docs/stage33_bridge.md. Links Q = h M, h = nearest group element; exponent = (1-t) beta sum_p Re Tr P(Q)/N + t S(h) + 2 kappa sum_links W(M).
//   all loop measurements are those of h; OC_BRN=n: every n sweeps a line BR <beta sum_p Re Tr P(Q)/N> <S(h)> <mean Re Tr M / N> (sums over the lattice, S with the scale on the command line).
// Speed: the products of the walks of a link come from a flat list with shared beginnings and a local table of the links they use; shapes whose couplings are all zero are skipped (not with LA_OPS; LA_ALLW=1 keeps them);
//   the nonlinear terms of the present element are kept between the hits; heatbath weights summed in blocks of 16 for the draw. Smearing: matrix product with vectors, SU(3) projection in batches of 8, SU(2) in closed form.
#define main heff_main
#include <algorithm>
#include <complex>
#include <map>
#include <cstring>
#include <memory>
#include "heff.cpp"
#undef main
#include "orbit/orbit_su2.hpp"
#include "orbit/orbit_su3.hpp"
template <int N> struct Br;   // continuous part of a link
template <> struct Br<3> { using T = gh::su3::M3; gh::su3::Orbit3 O; explicit Br(const std::string& g) : O(g) {} double hop(const T& m) const { return O.hop(m); } static double rt(const T& a, const T& b) { return gh::su3::retr(a, b); }
  static T small(Xo& R, double w) { return gh::su3::small(R, w); } static T un(const T& a) { return gh::su3::reunit(a); } static T el(const float* e) { T m; for (int k = 0; k < 9; ++k) { m.r[k] = e[k]; m.i[k] = e[9+k]; } return un(m); }
  static void out(const T& m, double* r, double* i) { for (int k = 0; k < 9; ++k) { r[k] = m.r[k]; i[k] = m.i[k]; } } static T zero() { return T{}; } static T one() { return gh::su3::one(); } static void ad(T& a, const T& b) { gh::su3::add(a, b); } };
template <> struct Br<2> { using T = gh::orbit::Quat; gh::orbit::Hop O; explicit Br(const std::string& g) : O(gh::orbit::parse_group(g)) {} double hop(const T& m) const { return O(m); } static double rt(const T& a, const T& b) { return 2*(a.w*b.w-a.x*b.x-a.y*b.y-a.z*b.z); }
  static T small(Xo& R, double w) { const double a = w*(2*R()-1)/2, z = 2*R()-1, f = 2*M_PI*R(), s = std::sqrt(1-z*z); return {std::cos(a), std::sin(a)*s*std::cos(f), std::sin(a)*s*std::sin(f), std::sin(a)*z}; } static T un(const T& a) { return gh::orbit::unit(a); }
  static T el(const float* e) { return un({e[0], e[5], e[1], e[4]}); }          // e = Re, Im of a00 a01 a10 a11
  static void out(const T& q, double* r, double* i) { r[0] = q.w; r[1] = q.y; r[2] = -q.y; r[3] = q.w; i[0] = q.z; i[1] = q.x; i[2] = q.x; i[3] = -q.z; } static T zero() { return {0, 0, 0, 0}; } static T one() { return {}; } static void ad(T& a, const T& b) { a = a+b; } };
template <int N> struct Mt { std::complex<float> a[N*N+(N == 3)]{}; };   // N = 3: one more entry, so that every row can be read and written as 8 floats
// matrix product with the rows of y as vectors: row i of the result = sum_k x(i,k) * row k of y, complex factor times vector = re * (yr, yi) + im * (-yi, yr)
inline Mt<2> mm(const Mt<2>& x, const Mt<2>& y) { typedef float V __attribute__((vector_size(16))); typedef int VI __attribute__((vector_size(16))); V r[2], j[2]; const V sg = {-1, 1, -1, 1}; const VI sw = {1, 0, 3, 2};
  for (int k = 0; k < 2; ++k) { std::memcpy(&r[k], &y.a[2*k], 16); j[k] = __builtin_shuffle(r[k], sw)*sg; } Mt<2> z;
  for (int i = 0; i < 2; ++i) { const V t = x.a[2*i].real()*r[0]+x.a[2*i].imag()*j[0]+x.a[2*i+1].real()*r[1]+x.a[2*i+1].imag()*j[1]; std::memcpy(&z.a[2*i], &t, 16); } return z; }
inline Mt<3> mm(const Mt<3>& x, const Mt<3>& y) { typedef float V __attribute__((vector_size(32))); typedef int VI __attribute__((vector_size(32))); V r[3], j[3]; const V sg = {-1, 1, -1, 1, -1, 1, 0, 0}, ms = {1, 1, 1, 1, 1, 1, 0, 0}; const VI sw = {1, 0, 3, 2, 5, 4, 7, 6};
  for (int k = 0; k < 3; ++k) { V t; std::memcpy(&t, &y.a[3*k], 32); r[k] = t*ms; j[k] = __builtin_shuffle(t, sw)*sg; } Mt<3> z;   // 8 floats per row: the last two belong to the next row or to the padding, set to zero
  for (int i = 0; i < 3; ++i) { const V t = x.a[3*i].real()*r[0]+x.a[3*i].imag()*j[0]+x.a[3*i+1].real()*r[1]+x.a[3*i+1].imag()*j[1]+x.a[3*i+2].real()*r[2]+x.a[3*i+2].imag()*j[2]; std::memcpy(&z.a[3*i], &t, 32); } return z; }   // stored in increasing order: each row overwrites the two zeros of the row before
template <int N> inline Mt<N> dag(const Mt<N>& x) { Mt<N> z; for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) z.a[N*i+j] = std::conj(x.a[N*j+i]); return z; }
// closest unitary matrix (Newton iteration of the polar decomposition), then determinant 1: covariant under gauge transformations.
// Sums of discrete links can be exactly singular: then, and if the N-th root of the determinant is ambiguous, the link o before the smearing step is kept (also covariant)
template <int N> inline Mt<N> proj(const Mt<N>& s, const Mt<N>& o) {
  if constexpr (N == 2) {   // a sum of SU(2) matrices is a real multiple of an SU(2) matrix (up to rounding): closest unitary = S / sqrt(det), determinant already 1
    const double ar = .5*(double(s.a[0].real())+s.a[3].real()), ai = .5*(double(s.a[0].imag())-s.a[3].imag()), br = .5*(double(s.a[1].real())-s.a[2].real()), bi = .5*(double(s.a[1].imag())+s.a[2].imag());
    const double n = ar*ar+ai*ai+br*br+bi*bi; if (!(n > .5e-8)) return o; const double f = 1/std::sqrt(n); Mt<N> z; z.a[0] = {float(f*ar), float(f*ai)}; z.a[1] = {float(f*br), float(f*bi)}; z.a[2] = {float(-f*br), float(f*bi)}; z.a[3] = {float(f*ar), float(-f*ai)}; return z;
  } else return o; }   // N = 3: proj3_batch
// N = 3: batch of up to 8 link sums, vectorised over the batch (Newton iteration, x <- (g x + (x^-1)^dagger / g) / 2 with Frobenius scaling g in the first three steps; phase of the determinant by a Newton cube root, atan2 only as fallback).
// out may be the same array as S. Lanes: 0 .. n-1 used, the rest padded with unit matrices.
inline void proj3_batch(const Mt<3>* S, const Mt<3>* O, Mt<3>* out, int n) {
  constexpr int W = 8; alignas(64) double xr[9][W], xi[9][W], cr[9][W], ci[9][W], dr[W], di[W], e[W], pr[W], pi[W]; bool bad[W], any = false;
  for (int l = 0; l < W; ++l) for (int i = 0; i < 9; ++i) { const std::complex<float> z = l < n ? S[l].a[i] : std::complex<float>(i % 4 == 0); xr[i][l] = z.real(); xi[i][l] = z.imag(); }
  auto unit = [&](int l) { for (int i = 0; i < 9; ++i) { xr[i][l] = i % 4 == 0; xi[i][l] = 0; } bad[l] = any = true; };
  auto cof = [&] { for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { const int a = 3*((i+1)%3), b = 3*((i+2)%3), f = (j+1)%3, g = (j+2)%3; const double *pr1 = xr[a+f], *pi1 = xi[a+f], *pr2 = xr[b+g], *pi2 = xi[b+g], *pr3 = xr[a+g], *pi3 = xi[a+g], *pr4 = xr[b+f], *pi4 = xi[b+f]; double *qr = cr[3*i+j], *qi = ci[3*i+j];
      #pragma omp simd
      for (int l = 0; l < W; ++l) { qr[l] = pr1[l]*pr2[l]-pi1[l]*pi2[l]-pr3[l]*pr4[l]+pi3[l]*pi4[l]; qi[l] = pr1[l]*pi2[l]+pi1[l]*pr2[l]-pr3[l]*pi4[l]-pi3[l]*pr4[l]; } }
    #pragma omp simd
    for (int l = 0; l < W; ++l) { dr[l] = xr[0][l]*cr[0][l]-xi[0][l]*ci[0][l]+xr[1][l]*cr[1][l]-xi[1][l]*ci[1][l]+xr[2][l]*cr[2][l]-xi[2][l]*ci[2][l]; di[l] = xr[0][l]*ci[0][l]+xi[0][l]*cr[0][l]+xr[1][l]*ci[1][l]+xi[1][l]*cr[1][l]+xr[2][l]*ci[2][l]+xi[2][l]*cr[2][l]; } };
  for (int l = 0; l < W; ++l) { bad[l] = false; double m = 0; for (int i = 0; i < 9; ++i) m += xr[i][l]*xr[i][l]+xi[i][l]*xi[i][l]; if (!(m > 1e-8)) { unit(l); continue; } m = std::sqrt(3/m); for (int i = 0; i < 9; ++i) { xr[i][l] *= m; xi[i][l] *= m; } }
  cof(); { bool ch = false; for (int l = 0; l < W; ++l) if (!bad[l] && dr[l]*dr[l]+di[l]*di[l] < 1e-8) { unit(l); ch = true; } if (ch) cof(); }
  for (int it = 0; it < 40; ++it) { if (it) cof(); alignas(64) double p[W], wr[W], wi[W];
    if (it < 3) { alignas(64) double c2[W]{}, x2[W]{}; for (int i = 0; i < 9; ++i) {
        #pragma omp simd
        for (int l = 0; l < W; ++l) { c2[l] += cr[i][l]*cr[i][l]+ci[i][l]*ci[i][l]; x2[l] += xr[i][l]*xr[i][l]+xi[i][l]*xi[i][l]; } }
      #pragma omp simd
      for (int l = 0; l < W; ++l) { const double d2 = dr[l]*dr[l]+di[l]*di[l], g = std::sqrt(std::sqrt(c2[l]/(d2*x2[l]))), q = .5/(g*d2); p[l] = .5*g; wr[l] = q*dr[l]; wi[l] = q*di[l]; } }
    else {
      #pragma omp simd
      for (int l = 0; l < W; ++l) { const double q = .5/(dr[l]*dr[l]+di[l]*di[l]); p[l] = .5; wr[l] = q*dr[l]; wi[l] = q*di[l]; } }
    for (int l = 0; l < W; ++l) e[l] = 0;
    for (int i = 0; i < 9; ++i) {
      #pragma omp simd
      for (int l = 0; l < W; ++l) { const double yr = p[l]*xr[i][l]+cr[i][l]*wr[l]+ci[i][l]*wi[l], yi = p[l]*xi[i][l]+cr[i][l]*wi[l]-ci[i][l]*wr[l]; e[l] += (yr-xr[i][l])*(yr-xr[i][l])+(yi-xi[i][l])*(yi-xi[i][l]); xr[i][l] = yr; xi[i][l] = yi; } }
    double em = 0; for (int l = 0; l < W; ++l) em = std::max(em, e[l]); if (em < 1e-9) break; }
  cof(); alignas(64) double ur[W], ui[W], ok[W];
  #pragma omp simd
  for (int l = 0; l < W; ++l) { const double f = 1/std::sqrt(dr[l]*dr[l]+di[l]*di[l]); ur[l] = dr[l]*f; ui[l] = -di[l]*f; double zr = 1, zi = 0;
    for (int k = 0; k < 6; ++k) { const double ar = zr*zr-zi*zi, ai = 2*zr*zi, m = zr*zr+zi*zi, q = 1/(m*m), tr = (ur[l]*ar+ui[l]*ai)*q, ti = (ui[l]*ar-ur[l]*ai)*q; zr = (2*zr+tr)*(1./3); zi = (2*zi+ti)*(1./3); }
    const double ar = zr*zr-zi*zi, ai = 2*zr*zi, rr = ar*zr-ai*zi-ur[l], ri = ar*zi+ai*zr-ui[l]; pr[l] = zr; pi[l] = zi; ok[l] = (rr*rr+ri*ri < 1e-20 && zr > .5) ? 1. : 0.; }
  for (int l = 0; l < n; ++l) { if (bad[l]) { out[l] = O[l]; continue; }
    if (ok[l] == 0.) { const double th = std::atan2(di[l], dr[l]); pr[l] = std::cos(th/3); pi[l] = -std::sin(th/3); }
    if (ur[l] < -(1-5e-9)) { out[l] = O[l]; continue; }   // |arg det| > pi - 1e-4: root ambiguous
    Mt<3> z; for (int i = 0; i < 9; ++i) z.a[i] = {float(xr[i][l]*pr[l]-xi[i][l]*pi[l]), float(xr[i][l]*pi[l]+xi[i][l]*pr[l])}; out[l] = z; } }
template <int N> inline void proj_all(std::vector<Mt<N>>& S, const std::vector<Mt<N>>& O) { const std::int64_t n = S.size(); if constexpr (N == 3) { for (std::int64_t i = 0; i < n; i += 8) proj3_batch(&S[i], &O[i], &S[i], int(std::min<std::int64_t>(8, n-i))); } else for (std::int64_t i = 0; i < n; ++i) S[i] = proj(S[i], O[i]); }
template <int N> int run(const std::vector<Cmat<N>>& gens, int ord, char** v) {
  constexpr int N2 = N*N; const char* xT = std::strchr(v[2], 'x'); const int L = atoi(v[2]), LT = xT ? atoi(xT+1) : L, th = atoi(v[6]), ms = atoi(v[7]); Xo R(strtoull(v[8], 0, 10)); constexpr int NF = 5; double C[20]{}; { const char* p = v[3]; for (int i = 0; i < 20 && *p; ++i) { char* e; C[i] = std::strtod(p, &e)*atof(v[4]); if (e == p) return 1; p = *e == ',' ? e+1 : e; } }
  const Tables<N> G(gens, ord);
  double bk = 0, bb = 0, bt = 1; const bool br = std::getenv("OC_BR"); if (br && std::sscanf(std::getenv("OC_BR"), "%lf:%lf:%lf", &bk, &bb, &bt) != 3) return 1;
  double C1[20]; for (int i = 0; i < 20; ++i) { C1[i] = C[i]; C[i] *= bt; } const double hb = (1-bt)*bb/N;
  const int hL = LT == L ? L : L + 65536*LT;                      // first number of a configuration file
  Lattice<4> lat({L, L, L, LT}); const std::int64_t V = lat.vol; std::vector<Id> h(4*V, 0); const std::string w = v[5];
  if (w == "hot") for (auto& x : h) x = G.rnd(R); else if (w != "cold") { FILE* f = std::fopen(v[5], "rb"); int hd[2]{}; if (!f || std::fread(hd, 4, 2, f) != 2 || hd[1] != G.n || L % (hd[0] & 65535) || LT % (hd[0] > 65535 ? hd[0] >> 16 : hd[0])) { std::fprintf(stderr, "bad config\n"); return 1; }
    const int l = hd[0] & 65535, lt = hd[0] > 65535 ? hd[0] >> 16 : l; std::vector<Id> q(4ll*l*l*l*lt); if (std::fread(q.data(), sizeof(Id), q.size(), f) != q.size()) return 1; std::fclose(f); std::array<int, 4> x; for (std::int64_t s = 0; s < V; ++s) { lat.coords(s, x); std::int64_t y = 0; for (int i = 3; i >= 0; --i) y = i == 3 ? x[3]%lt : y*l + x[i]%l; for (int m = 0; m < 4; ++m) h[4*s+m] = q[4*y+m]; } }
  std::vector<Id> ids; for (int z = 0; z < N; ++z) for (int i = 0; i < G.n0; ++i) ids.push_back(Id(i+512*z)); const int nh = int(ids.size());
  struct W { int n, k; int s[6]; }; std::vector<W> wk[4]; int cnt[4]{};                               // closed walks that start with the link +m; k = shape
  for (int m = 0; m < 4; ++m) for (int n : {4, 6}) { int s[6]; s[0] = m+1; int pos[4]{}; pos[m] = 1; auto rec = [&](auto&& self, int d) -> void { int left = 0; for (int x : pos) left += std::abs(x); if (left > n-d) return;
        if (d == n) { if (s[n-1] == -s[0]) return; W w{n, 0, {}}; std::copy(s, s+n, w.s); if (n == 6) { unsigned dm = 0; for (int i = 0; i < 6; ++i) dm |= 1u << std::abs(s[i]); bool par = true; for (int i = 0; i < 3; ++i) par &= s[i+3] == -s[i]; w.k = std::popcount(dm) == 2 ? 1 : par ? 3 : 2; } ++cnt[w.k]; wk[m].push_back(w); return; }
        for (int a = 1; a <= 4; ++a) for (int sg : {1, -1}) if (sg*a != -s[d-1]) { s[d] = sg*a; pos[a-1] += sg; self(self, d+1); pos[a-1] -= sg; } }; rec(rec, 1); }
  if (std::all_of(C1+NF, C1+20, [](double x) { return x == 0; })) for (auto& x : wk) std::erase_if(x, [](const W& w) { return w.k > 0; });
  if (!std::getenv("LA_OPS") && !std::getenv("LA_ALLW")) for (auto& x : wk) std::erase_if(x, [&](const W& w) { return std::all_of(C1+NF*w.k, C1+NF*w.k+NF, [](double c) { return c == 0; }); });   // shapes without coupling add nothing
  // the walks of one link in local form: the sites they visit (each one step from an earlier one), the links they use, and per walk the number of leading steps shared with the walk before (their product is reused)
  struct WL { std::vector<int> sp, sa, ls, la; std::vector<std::uint16_t> src, leaf; std::vector<std::uint8_t> code, used; } wl[4];   // product j+1 = product src[j] times link code[j] (2 * link + 1 for the inverse), product 0 = unit; leaf: the product of each walk
  for (int m = 0; m < 4; ++m) { WL& q = wl[m]; std::map<std::array<int, 4>, int> si; std::map<std::pair<int, int>, int> li; q.sp = {0}; q.sa = {0}; si[{0, 0, 0, 0}] = 0; const W* prev = nullptr; int nd[6]{};
    auto site = [&](const std::array<int, 4>& x, int from, int mv) { auto it = si.find(x); if (it != si.end()) return it->second; const int j = int(q.sp.size()); si[x] = j; q.sp.push_back(from); q.sa.push_back(mv); return j; };
    auto link = [&](int st, int a) { auto it = li.find({st, a}); if (it != li.end()) return it->second; const int j = int(q.ls.size()); li[{st, a}] = j; q.ls.push_back(st); q.la.push_back(a); return j; };
    for (const W& w : wk[m]) { std::array<int, 4> x{}; x[m] = 1; int cur = site(x, 0, m), c = 0; if (prev) while (c+1 < w.n && c+1 < prev->n && w.s[c+1] == prev->s[c+1]) ++c; prev = &w;
      for (int i = 1; i < w.n; ++i) { const int a = std::abs(w.s[i])-1; int cd; if (w.s[i] > 0) { cd = 2*link(cur, a); ++x[a]; cur = site(x, cur, a); } else { --x[a]; cur = site(x, cur, ~a); cd = 2*link(cur, a)+1; } if (i > c) { q.src.push_back(std::uint16_t(nd[i-1])); q.code.push_back(std::uint8_t(cd)); nd[i] = int(q.src.size()); } } q.leaf.push_back(std::uint16_t(nd[w.n-1])); }
    q.used = q.code; std::sort(q.used.begin(), q.used.end()); q.used.erase(std::unique(q.used.begin(), q.used.end()), q.used.end());
    if (q.sp.size() > 96 || q.ls.size() > 127 || q.src.size() > 600) { std::fprintf(stderr, "walk tables\n"); return 1; } }
  std::printf("# walks per link: plaquette %d rectangle %d chair %d parallelogram %d\n", cnt[0]/4, cnt[1]/4, cnt[2]/4, cnt[3]/4);
  double f = 1; std::vector<float> V1(4*512*N); bool has[4]{}; for (int k = 0; k < 4; ++k) { for (Id a : ids) { const double x = G.trc[a].real()/N, y = G.trc[a].imag()/N; V1[512*N*k+a] = float(C[NF*k+1]*x*x + C[NF*k+2]*y*y + C[NF*k+3]*x*x*x + (x > .9999 ? C[NF*k+4] : 0)); } for (int q = 1; q < NF; ++q) has[k] |= C[NF*k+q] != 0; } const bool fun = has[0] || has[1] || has[2] || has[3];
  const int nP = (nh+15)/16*16, nB = nP/16; std::vector<float> E9[2*N2], ew(nP, 0.f); std::vector<double> bsum(nB); for (int k = 0; k < 2*N2; ++k) for (Id a : ids) E9[k].push_back(G.el[a][k]); long ha = 0, hn = 0;
  using B3 = Br<N>; using BT = typename B3::T; std::unique_ptr<B3> bo; std::vector<BT> bm, bq, be; std::vector<double> bh; double wd = .4, safe = 0; long nac = 0, ntr = 0, ncr = 0; if (br) { bo = std::make_unique<B3>(v[1]); be.resize(512*N); for (Id a : ids) { float e[2*N2]; for (int k = 0; k < 2*N2; ++k) e[k] = G.el[a][k]; be[a] = B3::el(e); if (std::abs(bo->hop(be[a])-1) > 1e-6) { std::fprintf(stderr, "group orientation\n"); return 1; } }
    bm.assign(4*V, B3::one()); bh.assign(4*V, 1.); bq.resize(4*V); for (std::int64_t l = 0; l < 4*V; ++l) bq[l] = be[h[l]]; double mx = -9; for (Id a : ids) if (G.trc[a].real() < N-1e-3) mx = std::max(mx, double(G.trc[a].real())); safe = N-(N-mx)/4; }
  auto near = [&](const BT& y) { double b = -9; Id bi = 0; const BT d = dag(y); for (Id a : ids) { const double t = B3::rt(be[a], d); if (t > b) { b = t; bi = a; } } return bi; };
  auto fw = [&](std::int64_t s, int m) { return lat.neighbor_fwd(s, m); };
  auto sweep = [&] { for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) { float K[2*N2]{}; Id pl[128]; int pk[128], np = 0; const std::int64_t s1 = fw(s, m);
      const WL& q = wl[m]; std::int64_t st[96]; st[0] = s; for (std::size_t j = 1; j < q.sp.size(); ++j) st[j] = q.sa[j] >= 0 ? fw(st[q.sp[j]], q.sa[j]) : lat.neighbor_bwd(st[q.sp[j]], ~q.sa[j]);
      Id loc[256], T[601]; T[0] = 0; for (const int c : q.used) { const Id x = h[4*st[q.ls[c >> 1]]+q.la[c >> 1]]; loc[c] = c & 1 ? G.inv[x] : x; } { const int no = int(q.src.size()); const std::uint16_t* sr = q.src.data(); const std::uint8_t* cd = q.code.data(); for (int j = 0; j < no; ++j) T[j+1] = G(T[sr[j]], loc[cd[j]]); }
      float cck[4]; for (int k = 0; k < 4; ++k) cck[k] = float(f*C[NF*k]/N); const std::uint16_t* lf = q.leaf.data();
      for (const W& w : wk[m]) { const Id p = T[*lf++]; if (has[w.k]) { pk[np] = 512*N*w.k; pl[np++] = p; } const float cc = cck[w.k]; if (cc != 0) for (int k = 0; k < 2*N2; ++k) K[k] += cc*G.el[p][k]; }
      BT bs = B3::zero(); float Kt[2*N2]; const std::int64_t l = 4*s+m; if (br) { std::memcpy(Kt, K, sizeof K); if (hb != 0) { for (int n = 0; n < 4; ++n) if (n != m) { const std::int64_t sn = fw(s, n), d = lat.neighbor_bwd(s, n), dm = fw(d, m); B3::ad(bs, bq[4*s1+n]*dag(bq[4*s+n]*bq[4*sn+m])); B3::ad(bs, dag(bq[4*d+m]*bq[4*dm+n])*bq[4*d+n]); } double kr[N2], ki[N2]; B3::out(bm[l]*bs, kr, ki); for (int k = 0; k < N2; ++k) { K[k] += float(hb*kr[k]); K[N2+k] += float(hb*ki[k]); } } }
      std::fill(ew.begin(), ew.end(), 0.f); for (int x = 0; x < N; ++x) for (int k = 0; k < N; ++k) { const float br = K[N*k+x], bi = K[N2+N*k+x]; const float *p = E9[N*x+k].data(), *q = E9[N2+N*x+k].data(); float* o = ew.data(); for (int i = 0; i < nh; ++i) o[i] += p[i]*br - q[i]*bi; }
      // draw: weights in blocks of 16 with block sums in double (exact up to 1e-16, like the steps inside a block); if rounding leaves nothing, the largest weight is taken
      float mx = -1e30f; { float l8[8]; std::fill(l8, l8+8, -1e30f); const float* o = ew.data(); const int n8 = nh/8*8; for (int i = 0; i < n8; i += 8) for (int k = 0; k < 8; ++k) l8[k] = l8[k] > o[i+k] ? l8[k] : o[i+k]; for (int i = n8; i < nh; ++i) mx = std::max(mx, o[i]); for (float t : l8) mx = std::max(mx, t); }
      double tot = 0; { float* o = ew.data(); for (int i = 0; i < nh; ++i) o[i] = fexp(o[i]-mx); for (int i = nh; i < nP; ++i) o[i] = 0; for (int b = 0; b < nB; ++b) { double l4[4]{}; for (int i = 0; i < 16; i += 4) for (int k = 0; k < 4; ++k) l4[k] += o[16*b+i+k]; const double t = (l4[0]+l4[1])+(l4[2]+l4[3]); bsum[b] = t; tot += t; } } Id& u = h[4*s+m];
      float va[128], vb[128]; bool hv = false;   // vb: the nonlinear terms of the present element, kept between the hits
      for (int hit = 0; hit < (fun ? 3 : 1); ++hit) { double z = R()*tot; int b = 0; while (b < nB-1 && z >= bsum[b]) z -= bsum[b++]; int i = 0; { const float* o = &ew[16*b]; for (; i < 16; ++i) { if (z < o[i]) break; z -= o[i]; } if (i == 16) { i = 0; for (int k = 1; k < 16; ++k) if (o[k] > o[i]) i = k; } i += 16*b; if (!(ew[i] > 0)) { i = 0; for (int k = 1; k < nh; ++k) if (ew[k] > ew[i]) i = k; } } const Id n = ids[i]; if (n == u) continue;
        if (fun) { if (!hv) { for (int j = 0; j < np; ++j) vb[j] = V1[pk[j]+G(u, pl[j])]; hv = true; } double d = 0; for (int j = 0; j < np; ++j) { va[j] = V1[pk[j]+G(n, pl[j])]; d += va[j]-vb[j]; } ++hn; if (d < 0 && R() >= std::exp(f*d)) continue; ++ha; std::memcpy(vb, va, np*sizeof(float)); } u = n; }
      if (br) { bq[l] = be[u]*bm[l];
        for (int k = 0; k < 4; ++k) { const BT y = B3::un(B3::small(R, k == 3 ? 2.5*wd : wd)*bm[l]); const double e1 = bo->hop(y); if (k < 3) ++ntr; const double d = 2*bk*(e1-bh[l]) + hb*(B3::rt(be[u]*y, bs)-B3::rt(bq[l], bs)); if (d < 0 && R() >= std::exp(d)) continue; if (B3::rt(y, B3::one()) < safe && G.trc[near(y)].real() < N-1e-3) continue; bm[l] = y; bh[l] = e1; bq[l] = be[u]*y; if (k < 3) ++nac; }
        for (int k = 0; k < 3; ++k) { const BT y = B3::un(B3::small(R, k%2 ? wd : 2.5*wd)*bq[l]); const Id n = near(y); const BT q = dag(be[n])*y; const double e1 = bo->hop(q); double d = 2*bk*(e1-bh[l]) + hb*(B3::rt(y, bs)-B3::rt(bq[l], bs));   // moves across the borders between the regions of two elements
          if (n != u) { double g = 0; for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) g += (G.el[n][N*i+j]-G.el[u][N*i+j])*Kt[N*j+i] - (G.el[n][N2+N*i+j]-G.el[u][N2+N*i+j])*Kt[N2+N*j+i]; if (fun) for (int j = 0; j < np; ++j) g += f*(V1[pk[j]+G(n, pl[j])]-V1[pk[j]+G(u, pl[j])]); d += g; }
          if (d < 0 && R() >= std::exp(d)) continue; ncr += n != u; u = n; bm[l] = B3::un(q); bh[l] = e1; bq[l] = y; } } } };
  auto meas = [&] { double p = 0; for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) for (int n = m+1; n < 4; ++n) p += G.tr[G(G(h[4*s+m], h[4*fw(s, m)+n]), G.inv[G(h[4*s+n], h[4*fw(s, n)+m])])]; return 6-p/V; };
  const int nl = std::getenv("OC_LOOPS") ? atoi(std::getenv("OC_LOOPS")) : 0, nts = std::getenv("OC_TS") ? atoi(std::getenv("OC_TS")) : 0; double wb[10][3][3]{}; int wn[10]{};
  auto loops = [&](int blk) { std::vector<Id> ln[3]; for (int q = 0; q < 3; ++q) { ln[q].resize(4*V); for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) { std::int64_t y = s; for (int i = 0; i < q; ++i) y = lat.neighbor_fwd(y, m); ln[q][4*s+m] = q ? G(ln[q-1][4*s+m], h[4*y+m]) : h[4*s+m]; } }
    for (int q = 0; q < 3; ++q) for (int p = 0; p < 3; ++p) { double t = 0; for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) for (int n = 0; n < 4; ++n) if (n != m) { std::int64_t x = s, y = s; for (int i = 0; i <= q; ++i) x = lat.neighbor_fwd(x, m); for (int i = 0; i <= p; ++i) y = lat.neighbor_fwd(y, n); t += G.tr[G(G(ln[q][4*s+m], ln[p][4*x+n]), G.inv[G(ln[p][4*s+n], ln[q][4*y+m])])]; } wb[blk][q][p] += t/(12.*V); } ++wn[blk]; };
  double f0 = 1, f1 = 1; if (const char* q = std::getenv("LA_RAMP")) if (std::sscanf(q, "%lf:%lf", &f0, &f1) != 2) return 1;
  const bool ops = std::getenv("LA_OPS"); if (ops && !wk[0].empty() && cnt[1] && std::none_of(wk[0].begin(), wk[0].end(), [](const W& w) { return w.k > 0; })) { std::fprintf(stderr, "LA_OPS needs a six-link coupling\n"); return 1; }
  auto terms = [&] { double o[20]{}; for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) { const std::int64_t s1 = fw(s, m); for (const W& w : wk[m]) { std::int64_t y = s1; Id p = 0; for (int i = 1; i < w.n; ++i) { const int a = std::abs(w.s[i])-1; if (w.s[i] > 0) { p = G(p, h[4*y+a]); y = fw(y, a); } else { y = lat.neighbor_bwd(y, a); p = G(p, G.inv[h[4*y+a]]); } } p = G(h[4*s+m], p); const double x = G.trc[p].real()/N, z = G.trc[p].imag()/N; double* q = o+NF*w.k; q[0] += x; q[1] += x*x; q[2] += z*z; q[3] += x*x*x; q[4] += x > .9999; } }
    std::printf("OPS"); for (int i = 0; i < 20; ++i) std::printf(" %.7g", o[i]/(double(V)*cnt[i/NF])); double old[3][3]; std::memcpy(old, wb[0], sizeof old); loops(0); for (int q = 0; q < 3; ++q) for (int p = 0; p < 3; ++p) std::printf(" %.7g", wb[0][q][p]-old[q][p]); std::printf("\n"); };
  const int npl = std::getenv("OC_POLY") ? atoi(std::getenv("OC_POLY")) : 0; const double sc = atof(v[4]);
  auto poly = [&] { double pr = 0, pi = 0, e = 0; std::array<int, 4> x; std::int64_t n3 = 0;
    for (std::int64_t s = 0; s < V; ++s) { lat.coords(s, x); if (x[3]) continue; Id p = 0; std::int64_t y = s; for (int t = 0; t < LT; ++t) { p = G(p, h[4*y+3]); y = fw(y, 3); } pr += G.trc[p].real()/N; pi += G.trc[p].imag()/N; ++n3; }
    for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) { const std::int64_t s1 = fw(s, m); for (const W& w : wk[m]) { std::int64_t y = s1; Id p = 0; for (int i = 1; i < w.n; ++i) { const int a = std::abs(w.s[i])-1; if (w.s[i] > 0) { p = G(p, h[4*y+a]); y = fw(y, a); } else { y = lat.neighbor_bwd(y, a); p = G(p, G.inv[h[4*y+a]]); } } p = G(h[4*s+m], p); e += (C[NF*w.k]*G.trc[p].real()/N + V1[512*N*w.k+p])/w.n; } }
    std::printf("PL %.6f %.6f %.3f\n", pr/n3, pi/n3, e/sc); };
  const int nbr = br && std::getenv("OC_BRN") ? atoi(std::getenv("OC_BRN")) : 0;
  std::vector<float> V2(4*512*N); for (int k = 0; k < 4; ++k) for (Id a : ids) { const double x = G.trc[a].real()/N, y = G.trc[a].imag()/N; V2[512*N*k+a] = float(C1[NF*k]*x + C1[NF*k+1]*x*x + C1[NF*k+2]*y*y + C1[NF*k+3]*x*x*x + (x > .9999 ? C1[NF*k+4] : 0)); }
  auto brm = [&] { double pq = 0, e = 0, tm = 0; for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) { const std::int64_t s1 = fw(s, m); tm += B3::rt(bm[4*s+m], B3::one()); for (int n = m+1; n < 4; ++n) pq += B3::rt(bq[4*s+m]*bq[4*s1+n], dag(bq[4*s+n]*bq[4*fw(s, n)+m]));
      for (const W& w : wk[m]) { std::int64_t y = s1; Id p = 0; for (int i = 1; i < w.n; ++i) { const int a = std::abs(w.s[i])-1; if (w.s[i] > 0) { p = G(p, h[4*y+a]); y = fw(y, a); } else { y = lat.neighbor_bwd(y, a); p = G(p, G.inv[h[4*y+a]]); } } p = G(h[4*s+m], p); e += V2[512*N*w.k+p]/w.n; } } std::printf("BR %.4f %.4f %.6f\n", bb*pq/N, e, tm/(4*V*N)); };
  const int nto = std::getenv("OC_TOR") ? atoi(std::getenv("OC_TOR")) : 0; int lev[3] = {3, 8, 18}; if (const char* q = std::getenv("OC_TORN")) std::sscanf(q, "%d,%d,%d", lev, lev+1, lev+2); std::vector<double> tc(20*LT*9); int tn[20]{}; const bool glb = std::getenv("OC_GLB"); std::vector<double> gc(glb ? 20*LT*162 : 0), go(20*9);
  auto torel = [&](int blk) { std::vector<Mt<N>> A(3*V), B(3*V); for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 3; ++m) for (int k = 0; k < N2; ++k) A[3*s+m].a[k] = {G.el[h[4*s+m]][k], G.el[h[4*s+m]][N2+k]};
    std::vector<std::complex<double>> O(3*3*LT); std::vector<double> P(27*LT); std::array<int, 4> x; int st = 0;
    for (int l = 0; l < 3; ++l) { for (; st < lev[l]; ++st) { for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 3; ++m) { Mt<N> S = A[3*s+m]; const std::int64_t sm = fw(s, m); for (int n = 0; n < 3; ++n) if (n != m) { const std::int64_t sn = fw(s, n), b = lat.neighbor_bwd(s, n), bm = fw(b, m); const Mt<N> p = mm(mm(A[3*s+n], A[3*sn+m]), dag(A[3*sm+n])), q = mm(mm(dag(A[3*b+n]), A[3*b+m]), A[3*bm+n]); for (int k = 0; k < N2; ++k) S.a[k] += .5f*(p.a[k]+q.a[k]); } B[3*s+m] = S; } proj_all(B, A); A.swap(B); }
      for (std::int64_t s = 0; s < V; ++s) { lat.coords(s, x); for (int m = 0; m < 3; ++m) if (!x[m]) { Mt<N> p = A[3*s+m]; std::int64_t y = fw(s, m); for (int i = 1; i < L; ++i) { p = mm(p, A[3*y+m]); y = fw(y, m); } std::complex<double> t = 0; for (int i = 0; i < N; ++i) t += std::complex<double>(p.a[(N+1)*i]); O[(3*l+m)*LT+x[3]] += t/double(N*L); } }
      if (glb) { std::vector<Mt<N>> D(3*V); for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 3; ++m) D[3*s+m] = mm(A[3*s+m], A[3*fw(s, m)+m]);   // double links
        const double nm = 1./(double(N)*L*L*L); auto lp = [&](std::int64_t s, int m, int n, int a, int b) { const auto &X = a == 2 ? D : A, &Y = b == 2 ? D : A; std::int64_t u = fw(s, m), w = fw(s, n); if (a == 2) u = fw(u, m); if (b == 2) w = fw(w, n); const Mt<N> p = mm(X[3*s+m], Y[3*u+n]), q = mm(Y[3*s+n], X[3*w+m]); double t = 0; for (int k = 0; k < N2; ++k) t += p.a[k].real()*q.a[k].real()+p.a[k].imag()*q.a[k].imag(); return t*nm; };
        for (std::int64_t s = 0; s < V; ++s) { lat.coords(s, x); for (int e = 0; e < 3; ++e) { const int m = (e+1)%3, n = (e+2)%3; double* q = &P[27*x[3]+9*l+e]; q[0] += lp(s, m, n, 1, 1); q[3] += .5*(lp(s, m, n, 2, 1)+lp(s, m, n, 1, 2)); q[6] += lp(s, m, n, 2, 2); } } } }
    for (int d = 0; d < LT; ++d) for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { double c = 0; for (int m = 0; m < 3; ++m) for (int t = 0; t < LT; ++t) c += (O[(3*i+m)*LT+(t+d)%LT]*std::conj(O[(3*j+m)*LT+t])).real(); tc[9*(LT*blk+d)+3*i+j] += c/(3*LT); } ++tn[blk];
    if (glb) { std::vector<double> W(27*LT); for (int t = 0; t < LT; ++t) for (int i = 0; i < 9; ++i) { const double* q = &P[27*t+3*i]; double* w = &W[27*t+3*i]; w[0] = (q[0]+q[1]+q[2])/3; w[1] = (q[0]-q[1])/std::sqrt(2.); w[2] = (q[0]+q[1]-2*q[2])/std::sqrt(6.); go[9*blk+i] += w[0]/LT; }
      for (int d = 0; d < LT; ++d) for (int t = 0; t < LT; ++t) { const double *a = &W[27*((t+d)%LT)], *b = &W[27*t]; double* q = &gc[162*(LT*blk+d)]; for (int i = 0; i < 9; ++i) for (int j = 0; j < 9; ++j) { q[9*i+j] += a[3*i]*b[3*j]/LT; q[81+9*i+j] += (a[3*i+1]*b[3*j+1]+a[3*i+2]*b[3*j+2])/(2*LT); } } } };
  const auto t0 = std::chrono::steady_clock::now(); for (int t = 0; t < th; ++t) { f = f0*std::pow(f1/f0, (t+1.)/th); sweep(); if (br && t % 10 == 9) { wd = std::min(1.5, wd*(nac > .5*ntr ? 1.1 : .9)); nac = ntr = 0; } } f = f1; ncr = 0;
  if (std::getenv("OC_GT")) { std::vector<Id> g(V); for (auto& x : g) x = G.rnd(R); for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) h[4*s+m] = G(G(g[s], h[4*s+m]), G.inv[g[fw(s, m)]]); if (nto) torel(0); }   // test: random gauge transformation, then one measurement
  Stats sa; double ta = 0; for (int t = 0; t < ms; ++t) { sweep(); const double a = meas(); sa.add(a); ta += a; if (nts && t % nts == nts-1) { std::printf("TS %d %.4f\n", t+1, ta/nts); std::fflush(stdout); ta = 0; } if (npl && t % npl == npl-1) poly(); if (nbr && t % nbr == nbr-1) brm(); if (nto && t % nto == nto-1) torel(std::min(19, int(20ll*t/ms))); if (nl && t % nl == 0) { if (ops) terms(); else loops(std::min(9, 10*t/ms)); } }
  const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
  if (const char* sv = std::getenv("OC_SAVE")) { std::vector<Id> q(4*V); std::array<int, 4> x; for (std::int64_t s = 0; s < V; ++s) { lat.coords(s, x); std::int64_t y = 0; for (int i = 3; i >= 0; --i) y = i == 3 ? x[3] : y*L + x[i]; for (int m = 0; m < 4; ++m) q[4*y+m] = h[4*s+m]; } const int hd[2] = {hL, G.n}; FILE* f = std::fopen(sv, "wb"); if (!f) return 1; std::fwrite(hd, 4, 2, f); std::fwrite(q.data(), sizeof(Id), q.size(), f); std::fclose(f); }
  std::printf("# loopact group=%s L=%s kappa=0 r=0 beta=%s c=%s start=%s therm=%d meas=%d seed=%s\n# a err tau | acceptance ms/sweep\n%.6f %.6f %.1f  %.3f %.2f\n", v[1], v[2], v[4], v[3], v[5], th, ms, v[8], sa.mean(), sa.tau_error(), sa.tau_int(), hn ? double(ha)/hn : 1., 1e3*sec/(th+ms));
  if (br) std::printf("# path kappa=%g beta=%g t=%g  M acceptance %.3f step %.3f  element changes by M moves per link and sweep %.4f\n", bk, bb, bt, double(nac)/std::max(1l, ntr), wd, double(ncr)/(4.*V*ms));
  if (nto) for (int b = 0; b < 20; ++b) for (int d = 0; d <= LT/2; ++d) { std::printf("TOR %d %d", b, d); for (int k = 0; k < 9; ++k) std::printf(" %.8g", tc[9*(LT*b+d)+k]/std::max(1, tn[b])); std::printf("\n"); }
  if (nto && glb) for (int b = 0; b < 20; ++b) { std::printf("GLO %d", b); for (int k = 0; k < 9; ++k) std::printf(" %.13g", go[9*b+k]/std::max(1, tn[b])); std::printf("\n"); for (int d = 0; d <= std::min(LT/2, 6); ++d) for (int c = 0; c < 2; ++c) { std::printf("GLB %d %d %d", b, d, c); for (int k = 0; k < 81; ++k) std::printf(" %.13g", gc[162*(LT*b+d)+81*c+k]/std::max(1, tn[b])); std::printf("\n"); } }
  if (nl) for (int b = 0; b < 10; ++b) { std::printf("LOOP %d", b); for (int q = 0; q < 3; ++q) for (int p = 0; p < 3; ++p) std::printf(" %.8f", wb[b][q][p]/std::max(1, wn[b])); std::printf("\n"); }
  return 0; }
int main(int c, char** v) {
  if (c < 9) { std::fprintf(stderr, "usage: see the head of src/loopact.cpp\n"); return 1; }
  const std::string g = v[1];
  if (g == "2T") return run<2>(gens_2T(), 24, v);
  if (g == "2O") return run<2>(gens_2O(), 48, v);
  if (g == "2I") return run<2>(gens_2I(), 120, v);
  if (g == "S108") return run<3>(gens_Sigma108(), 108, v);
  if (g == "S216") return run<3>(gens_Sigma216(), 216, v);
  if (g == "S648") return run<3>(gens_Sigma648(), 648, v);
  if (g == "S1080") return run<3>(gens_Sigma1080(), 1080, v);
  std::fprintf(stderr, "unknown group %s\n", v[1]); return 1; }
