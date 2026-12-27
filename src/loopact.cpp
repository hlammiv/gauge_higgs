// Discrete-link action with loops up to six links (docs/stage29_tuned.md), all groups (2T, 2O, 2I: Tr/2, im = 0): exponent = sum over loops of shape k (0 plaquette, 1 rectangle, 2 chair, 3 parallelogram) and
// functions f (re, re^2, im^2, re^3, delta(loop = 1); re + i im = Tr/3) of c[k][f] f(loop), every loop once. h: heatbath of the linear part, accept step for the rest.
//   loopact <group> <L> <couplings: up to 20 numbers with commas, shape-major, missing = 0> <scale> <hot|cold|file> <therm> <meas> <seed>
// Environment as oneclu: OC_TS, OC_SAVE, OC_LOOPS. LA_RAMP=f0:f1 multiplies all couplings by a factor going from f0 to f1 during therm (cooling). LA_OPS=1: with OC_LOOPS=n, prints after every n-th sweep the 20 averages of the terms and the nine loops W(q,p) (for scripts/loop_opt.py).
// <L> can be LxT (e.g. 16x5): L^3 x T, time = direction 3; a saved lattice whose sides divide L and T is repeated periodically. OC_POLY=n: every n sweeps a line PL <Re P> <Im P> <E>, P = volume average of the time-like Polyakov loop / N, E = exponent of the weight at scale 1 (for reweighting in the scale; scripts/poly_fss.py).
// OC_TOR=n: every n sweeps correlators in direction 3 of spatially winding Polyakov loops at zero momentum, links smeared in SU(N) (APE, spatial staples, weight .5, OC_TORN=a,b,c steps, default 3,8,18);
//   lines TOR <block 0-19> <t> and the 3 x 3 matrix between smearing levels, block averages (scripts/torelon.py: string tension).
// OC_BR=kappa:beta:t: path from the Higgs theory (t = 0) to this action (t = 1), docs/stage33_bridge.md. Links Q = h M, h = nearest group element; exponent = (1-t) beta sum_p Re Tr P(Q)/N + t S(h) + 2 kappa sum_links W(M).
//   all loop measurements are those of h; OC_BRN=n: every n sweeps a line BR <beta sum_p Re Tr P(Q)/N> <S(h)> <mean Re Tr M / N> (sums over the lattice, S with the scale on the command line).
#define main heff_main
#include <complex>
#include <cstring>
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
template <int N> struct Mt { std::complex<float> a[N*N]; };
template <int N> inline Mt<N> mm(const Mt<N>& x, const Mt<N>& y) { Mt<N> z; for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) { float re = 0, im = 0; for (int k = 0; k < N; ++k) { const auto p = x.a[N*i+k], q = y.a[N*k+j]; re += p.real()*q.real()-p.imag()*q.imag(); im += p.real()*q.imag()+p.imag()*q.real(); } z.a[N*i+j] = {re, im}; } return z; }
template <int N> inline Mt<N> dag(const Mt<N>& x) { Mt<N> z; for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) z.a[N*i+j] = std::conj(x.a[N*j+i]); return z; }
// closest unitary matrix (Newton iteration of the polar decomposition), then determinant 1: covariant under gauge transformations.
// Sums of discrete links can be exactly singular: then, and if the N-th root of the determinant is ambiguous, the link o before the smearing step is kept (also covariant)
template <int N> inline Mt<N> proj(const Mt<N>& s, const Mt<N>& o) { using D = std::complex<double>; D x[N*N], c[N*N], d; for (int i = 0; i < N*N; ++i) x[i] = D(s.a[i]);
  auto cof = [&] { if constexpr (N == 2) { c[0] = x[3]; c[1] = -x[2]; c[2] = -x[1]; c[3] = x[0]; d = x[0]*x[3]-x[1]*x[2]; } else { for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { const int a = (i+1)%3, b = (i+2)%3, e = (j+1)%3, f = (j+2)%3; c[3*i+j] = x[3*a+e]*x[3*b+f]-x[3*a+f]*x[3*b+e]; } d = x[0]*c[0]+x[1]*c[1]+x[2]*c[2]; } };
  { double n = 0; for (auto& z : x) n += std::norm(z); if (!(n > 1e-8)) return o; n = std::sqrt(N/n); for (auto& z : x) z *= n; cof(); if (std::abs(d) < 1e-4) return o; }
  for (int it = 0; it < 40; ++it) { cof(); double e = 0; for (int i = 0; i < N*N; ++i) { const D y = .5*(x[i]+std::conj(c[i]/d)); e += std::norm(y-x[i]); x[i] = y; } if (e < 1e-9) break; }
  cof(); if (std::abs(std::arg(d)) > M_PI-1e-4) return o; const D ph = std::polar(1., -std::arg(d)/N); Mt<N> z; for (int i = 0; i < N*N; ++i) z.a[i] = std::complex<float>(x[i]*ph); return z; }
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
  std::printf("# walks per link: plaquette %d rectangle %d chair %d parallelogram %d\n", cnt[0]/4, cnt[1]/4, cnt[2]/4, cnt[3]/4);
  double f = 1; std::vector<float> V1(4*512*N); bool has[4]{}; for (int k = 0; k < 4; ++k) { for (Id a : ids) { const double x = G.trc[a].real()/N, y = G.trc[a].imag()/N; V1[512*N*k+a] = float(C[NF*k+1]*x*x + C[NF*k+2]*y*y + C[NF*k+3]*x*x*x + (x > .9999 ? C[NF*k+4] : 0)); } for (int q = 1; q < NF; ++q) has[k] |= C[NF*k+q] != 0; } const bool fun = has[0] || has[1] || has[2] || has[3];
  std::vector<float> E9[2*N2], ew(nh); for (int k = 0; k < 2*N2; ++k) for (Id a : ids) E9[k].push_back(G.el[a][k]); long ha = 0, hn = 0;
  using B3 = Br<N>; using BT = typename B3::T; std::unique_ptr<B3> bo; std::vector<BT> bm, bq, be; std::vector<double> bh; double wd = .4, safe = 0; long nac = 0, ntr = 0, ncr = 0; if (br) { bo = std::make_unique<B3>(v[1]); be.resize(512*N); for (Id a : ids) { float e[2*N2]; for (int k = 0; k < 2*N2; ++k) e[k] = G.el[a][k]; be[a] = B3::el(e); if (std::abs(bo->hop(be[a])-1) > 1e-6) { std::fprintf(stderr, "group orientation\n"); return 1; } }
    bm.assign(4*V, B3::one()); bh.assign(4*V, 1.); bq.resize(4*V); for (std::int64_t l = 0; l < 4*V; ++l) bq[l] = be[h[l]]; double mx = -9; for (Id a : ids) if (G.trc[a].real() < N-1e-3) mx = std::max(mx, double(G.trc[a].real())); safe = N-(N-mx)/4; }
  auto near = [&](const BT& y) { double b = -9; Id bi = 0; const BT d = dag(y); for (Id a : ids) { const double t = B3::rt(be[a], d); if (t > b) { b = t; bi = a; } } return bi; };
  auto fw = [&](std::int64_t s, int m) { return lat.neighbor_fwd(s, m); };
  auto sweep = [&] { for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) { float K[2*N2]{}; Id pl[128]; int pk[128], np = 0; const std::int64_t s1 = fw(s, m);
      for (const W& w : wk[m]) { std::int64_t y = s1; Id p = 0; for (int i = 1; i < w.n; ++i) { const int a = std::abs(w.s[i])-1; if (w.s[i] > 0) { p = G(p, h[4*y+a]); y = fw(y, a); } else { y = lat.neighbor_bwd(y, a); p = G(p, G.inv[h[4*y+a]]); } } if (has[w.k]) { pk[np] = 512*N*w.k; pl[np++] = p; } const float cc = float(f*C[NF*w.k]/N); if (cc != 0) for (int k = 0; k < 2*N2; ++k) K[k] += cc*G.el[p][k]; }
      BT bs = B3::zero(); float Kt[2*N2]; const std::int64_t l = 4*s+m; if (br) { std::memcpy(Kt, K, sizeof K); if (hb != 0) { for (int n = 0; n < 4; ++n) if (n != m) { const std::int64_t sn = fw(s, n), d = lat.neighbor_bwd(s, n), dm = fw(d, m); B3::ad(bs, bq[4*s1+n]*dag(bq[4*s+n]*bq[4*sn+m])); B3::ad(bs, dag(bq[4*d+m]*bq[4*dm+n])*bq[4*d+n]); } double kr[N2], ki[N2]; B3::out(bm[l]*bs, kr, ki); for (int k = 0; k < N2; ++k) { K[k] += float(hb*kr[k]); K[N2+k] += float(hb*ki[k]); } } }
      std::fill(ew.begin(), ew.end(), 0.f); for (int x = 0; x < N; ++x) for (int k = 0; k < N; ++k) { const float br = K[N*k+x], bi = K[N2+N*k+x]; const float *p = E9[N*x+k].data(), *q = E9[N2+N*x+k].data(); float* o = ew.data(); for (int i = 0; i < nh; ++i) o[i] += p[i]*br - q[i]*bi; }
      float mx = -1e30f; for (float x : ew) mx = std::max(mx, x); double tot = 0; for (int i = 0; i < nh; ++i) ew[i] = fexp(ew[i]-mx); for (float x : ew) tot += x; Id& u = h[4*s+m];
      for (int hit = 0; hit < (fun ? 3 : 1); ++hit) { double z = R()*tot; int i = 0; while (i < nh-1 && z >= ew[i]) z -= ew[i++]; const Id n = ids[i]; if (n == u) continue;
        if (fun) { double d = 0; for (int j = 0; j < np; ++j) d += V1[pk[j]+G(n, pl[j])]-V1[pk[j]+G(u, pl[j])]; ++hn; if (d < 0 && R() >= std::exp(f*d)) continue; ++ha; } u = n; }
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
  const int nto = std::getenv("OC_TOR") ? atoi(std::getenv("OC_TOR")) : 0; int lev[3] = {3, 8, 18}; if (const char* q = std::getenv("OC_TORN")) std::sscanf(q, "%d,%d,%d", lev, lev+1, lev+2); std::vector<double> tc(20*LT*9); int tn[20]{};
  auto torel = [&](int blk) { std::vector<Mt<N>> A(3*V), B(3*V); for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 3; ++m) for (int k = 0; k < N2; ++k) A[3*s+m].a[k] = {G.el[h[4*s+m]][k], G.el[h[4*s+m]][N2+k]};
    std::vector<std::complex<double>> O(3*3*LT); std::array<int, 4> x; int st = 0;
    for (int l = 0; l < 3; ++l) { for (; st < lev[l]; ++st) { for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 3; ++m) { Mt<N> S = A[3*s+m]; const std::int64_t sm = fw(s, m); for (int n = 0; n < 3; ++n) if (n != m) { const std::int64_t sn = fw(s, n), b = lat.neighbor_bwd(s, n), bm = fw(b, m); const Mt<N> p = mm(mm(A[3*s+n], A[3*sn+m]), dag(A[3*sm+n])), q = mm(mm(dag(A[3*b+n]), A[3*b+m]), A[3*bm+n]); for (int k = 0; k < N2; ++k) S.a[k] += .5f*(p.a[k]+q.a[k]); } B[3*s+m] = proj(S, A[3*s+m]); } A.swap(B); }
      for (std::int64_t s = 0; s < V; ++s) { lat.coords(s, x); for (int m = 0; m < 3; ++m) if (!x[m]) { Mt<N> p = A[3*s+m]; std::int64_t y = fw(s, m); for (int i = 1; i < L; ++i) { p = mm(p, A[3*y+m]); y = fw(y, m); } std::complex<double> t = 0; for (int i = 0; i < N; ++i) t += std::complex<double>(p.a[(N+1)*i]); O[(3*l+m)*LT+x[3]] += t/double(N*L); } } }
    for (int d = 0; d < LT; ++d) for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { double c = 0; for (int m = 0; m < 3; ++m) for (int t = 0; t < LT; ++t) c += (O[(3*i+m)*LT+(t+d)%LT]*std::conj(O[(3*j+m)*LT+t])).real(); tc[9*(LT*blk+d)+3*i+j] += c/(3*LT); } ++tn[blk]; };
  const auto t0 = std::chrono::steady_clock::now(); for (int t = 0; t < th; ++t) { f = f0*std::pow(f1/f0, (t+1.)/th); sweep(); if (br && t % 10 == 9) { wd = std::min(1.5, wd*(nac > .5*ntr ? 1.1 : .9)); nac = ntr = 0; } } f = f1; ncr = 0;
  if (std::getenv("OC_GT")) { std::vector<Id> g(V); for (auto& x : g) x = G.rnd(R); for (std::int64_t s = 0; s < V; ++s) for (int m = 0; m < 4; ++m) h[4*s+m] = G(G(g[s], h[4*s+m]), G.inv[g[fw(s, m)]]); if (nto) torel(0); }   // test: random gauge transformation, then one measurement
  Stats sa; double ta = 0; for (int t = 0; t < ms; ++t) { sweep(); const double a = meas(); sa.add(a); ta += a; if (nts && t % nts == nts-1) { std::printf("TS %d %.4f\n", t+1, ta/nts); std::fflush(stdout); ta = 0; } if (npl && t % npl == npl-1) poly(); if (nbr && t % nbr == nbr-1) brm(); if (nto && t % nto == nto-1) torel(std::min(19, int(20ll*t/ms))); if (nl && t % nl == 0) { if (ops) terms(); else loops(std::min(9, 10*t/ms)); } }
  const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
  if (const char* sv = std::getenv("OC_SAVE")) { std::vector<Id> q(4*V); std::array<int, 4> x; for (std::int64_t s = 0; s < V; ++s) { lat.coords(s, x); std::int64_t y = 0; for (int i = 3; i >= 0; --i) y = i == 3 ? x[3] : y*L + x[i]; for (int m = 0; m < 4; ++m) q[4*y+m] = h[4*s+m]; } const int hd[2] = {hL, G.n}; FILE* f = std::fopen(sv, "wb"); if (!f) return 1; std::fwrite(hd, 4, 2, f); std::fwrite(q.data(), sizeof(Id), q.size(), f); std::fclose(f); }
  std::printf("# loopact group=%s L=%s kappa=0 r=0 beta=%s c=%s start=%s therm=%d meas=%d seed=%s\n# a err tau | acceptance ms/sweep\n%.6f %.6f %.1f  %.3f %.2f\n", v[1], v[2], v[4], v[3], v[5], th, ms, v[8], sa.mean(), sa.tau_error(), sa.tau_int(), hn ? double(ha)/hn : 1., 1e3*sec/(th+ms));
  if (br) std::printf("# path kappa=%g beta=%g t=%g  M acceptance %.3f step %.3f  element changes by M moves per link and sweep %.4f\n", bk, bb, bt, double(nac)/std::max(1l, ntr), wd, double(ncr)/(4.*V*ms));
  if (nto) for (int b = 0; b < 20; ++b) for (int d = 0; d <= LT/2; ++d) { std::printf("TOR %d %d", b, d); for (int k = 0; k < 9; ++k) std::printf(" %.8g", tc[9*(LT*b+d)+k]/std::max(1, tn[b])); std::printf("\n"); }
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
