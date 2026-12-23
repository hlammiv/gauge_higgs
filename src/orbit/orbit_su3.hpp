#pragma once
// ORBIT-LOCKED SU(3)+Higgs in unitary gauge, for ANY finite subgroup H whose singlet in the Higgs irrep (p,q) has multiplicity one:
//   S = beta sum_p (1 - 1/3 Re Tr U_p) - 2 kappa sum_links W(U),   W(U) = Re <phi_0| D^(p,q)(U) |phi_0>,  |phi_0| = 1.
// Exact reference: W(U) = Re (1/|H|) sum_{h in H} chi_(p,q)(h U)   (the projector on the singlet), hop_ref().
// Fast form: the irrep (p,q) is the space of polynomials f(z,w), degree p in z and q in w, on flags z.w = 0 (z -> U z, w -> conj(U) w). phi_0 is the
// H-invariant F, and <phi_0|D(U)|phi_0> = sum_i d_i F(U^dag z_i, U^T w_i) with dim(p,q) fixed points and weights d_i, solved once at start-up from hop_ref.
// Adding a subgroup = one line in group_spec(). Same (beta, kappa) normalization as orbit_su2.hpp.
#include "core/geometry.hpp"
#include "orbit/xoshiro.hpp"
#include "rep/finite_subgroups.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>
namespace gh::su3 {
using C = std::complex<double>;
struct M3 { double r[9], i[9]; };                                           // row major
inline M3 one() { M3 m{}; m.r[0] = m.r[4] = m.r[8] = 1; return m; }
inline M3 operator*(const M3& a, const M3& b) { M3 c; for (int x = 0; x < 3; ++x) for (int y = 0; y < 3; ++y) { double s = 0, t = 0;
  for (int k = 0; k < 3; ++k) { s += a.r[3*x+k]*b.r[3*k+y] - a.i[3*x+k]*b.i[3*k+y]; t += a.r[3*x+k]*b.i[3*k+y] + a.i[3*x+k]*b.r[3*k+y]; } c.r[3*x+y] = s; c.i[3*x+y] = t; } return c; }
inline M3 dag(const M3& a) { M3 c; for (int x = 0; x < 3; ++x) for (int y = 0; y < 3; ++y) { c.r[3*x+y] = a.r[3*y+x]; c.i[3*x+y] = -a.i[3*y+x]; } return c; }
inline void add(M3& a, const M3& b) { for (int k = 0; k < 9; ++k) { a.r[k] += b.r[k]; a.i[k] += b.i[k]; } }
inline double retr(const M3& a, const M3& b) { double s = 0; for (int x = 0; x < 3; ++x) for (int k = 0; k < 3; ++k) s += a.r[3*x+k]*b.r[3*k+x] - a.i[3*x+k]*b.i[3*k+x]; return s; }   // Re Tr(ab)
inline M3 reunit(const M3& a) {   // Gram-Schmidt rows, third row = conj(cross)
  C u[3], v[3]; double n = 0; for (int k = 0; k < 3; ++k) { u[k] = {a.r[k], a.i[k]}; v[k] = {a.r[3+k], a.i[3+k]}; n += std::norm(u[k]); } n = 1/std::sqrt(n); C p = 0; for (auto& x : u) x *= n;
  for (int k = 0; k < 3; ++k) p += std::conj(u[k])*v[k]; n = 0; for (int k = 0; k < 3; ++k) { v[k] -= p*u[k]; n += std::norm(v[k]); } n = 1/std::sqrt(n); for (auto& x : v) x *= n;
  M3 m; for (int k = 0; k < 3; ++k) { const C w = std::conj(u[(k+1)%3]*v[(k+2)%3] - u[(k+2)%3]*v[(k+1)%3]); m.r[k] = u[k].real(); m.i[k] = u[k].imag(); m.r[3+k] = v[k].real(); m.i[3+k] = v[k].imag(); m.r[6+k] = w.real(); m.i[6+k] = w.imag(); } return m; }
inline M3 from(const Cmat<3>& a) { M3 m; for (int x = 0; x < 3; ++x) for (int y = 0; y < 3; ++y) { m.r[3*x+y] = a(x,y).real(); m.i[3*x+y] = a(x,y).imag(); } return m; }
inline M3 haar(Xo& R) { M3 m; for (int k = 0; k < 9; ++k) { m.r[k] = R.gauss(); m.i[k] = R.gauss(); } return reunit(m); }
inline M3 small(Xo& R, double w) {   // small SU(2) rotation in a random SU(2) subgroup; symmetric proposal
  double a[3] = {w*(2*R()-1), w*(2*R()-1), w*(2*R()-1)}; const double n = 1/std::sqrt(1+a[0]*a[0]+a[1]*a[1]+a[2]*a[2]); const int k = std::min(2, int(3*R())), x = k == 2 ? 1 : 0, y = k == 0 ? 1 : 2;
  M3 m = one(); m.r[4*x] = m.r[4*y] = n; m.i[4*x] = n*a[2]; m.i[4*y] = -n*a[2]; m.r[3*x+y] = n*a[1]; m.i[3*x+y] = n*a[0]; m.r[3*y+x] = -n*a[1]; m.i[3*y+x] = n*a[0]; return m; }

struct GroupSpec { std::string name; int order, p, q; std::vector<Cmat<3>> gens; };
inline GroupSpec group_spec(const std::string& s) {
  if (s == "S108")  return {"Sigma(36x3)",  108,  2, 2, gens_Sigma108()};
  if (s == "S180")  return {"Sigma(60)xZ3",  180,  3, 3, gens_Sigma180()};
  if (s == "S504")  return {"Sigma(168)xZ3", 504,  6, 0, gens_Sigma504()};
  if (s == "S216")  return {"Sigma(72x3)",  216,  4, 1, gens_Sigma216()};
  if (s == "S648")  return {"Sigma(216x3)", 648,  3, 3, gens_Sigma648()};
  if (s == "S1080") return {"Sigma(360x3)", 1080, 6, 0, gens_Sigma1080()};
  throw std::runtime_error("group must be S108, S180, S216, S504, S648 or S1080"); }
inline int dim_pq(int p, int q) { return (p+1)*(q+1)*(p+q+2)/2; }
inline C chi_pq(C t, int p, int q) {   // SU(3) character from the trace
  auto h = [&](C t, int n) { C a = 1, b = 0, c = 0; for (int k = 1; k <= n; ++k) { const C d = t*a - std::conj(t)*b + c; c = b; b = a; a = d; } return n < 0 ? C(0) : a; };
  return h(t, p)*std::conj(h(t, q)) - h(t, p-1)*std::conj(h(t, q-1)); }

struct Orbit3 {
  GroupSpec sp; std::vector<M3> H; int nz = 0;                               // nz = |H|/3 representatives modulo the centre
  std::vector<double> hr[9], hi[9];                                          // representatives, structure of arrays
  int D; struct Mon { signed char e[6]; double r, i; }; std::vector<Mon> mon; std::vector<double> pz[12], dr, di; double fit = 0;
  explicit Orbit3(const std::string& g) : sp(group_spec(g)), D(dim_pq(sp.p, sp.q)) {
    for (auto& m : close_group<3>(sp.gens)) H.push_back(from(m)); if ((int)H.size() != sp.order) throw std::runtime_error("group order");
    const C w = std::polar(1.0, 2*kPi/3); std::vector<char> used(H.size(), 0);
    for (std::size_t a = 0; a < H.size(); ++a) if (!used[a]) { ++nz; for (int k = 0; k < 9; ++k) { hr[k].push_back(H[a].r[k]); hi[k].push_back(H[a].i[k]); } int f = 0;
      for (std::size_t b = a; b < H.size(); ++b) { const C t = trd(H[a], H[b]); for (int z = 0; z < 3; ++z) if (std::abs(t - 3.0*std::pow(w, z)) < 1e-6) { used[b] = 1; ++f; } } if (f != 3) throw std::runtime_error("centre not in H"); }
    if (std::abs(ref(one()) - 1.0) > 1e-9) throw std::runtime_error("singlet multiplicity is not 1");
    build(); }
  static C trd(const M3& a, const M3& b) { C t = 0; for (int k = 0; k < 9; ++k) t += C(a.r[k], -a.i[k])*C(b.r[k], b.i[k]); return t; }   // Tr(a^dag b)
  C ref(const M3& U) const { C s = 0; for (int a = 0; a < nz; ++a) { C t = 0; for (int x = 0; x < 3; ++x) for (int k = 0; k < 3; ++k) t += C(hr[3*x+k][a], hi[3*x+k][a])*C(U.r[3*k+x], U.i[3*k+x]); s += chi_pq(t, sp.p, sp.q); } return s/double(nz); }
  double hop_ref(const M3& U) const { return ref(U).real(); }
  static C ipow(C z, int n) { C r = 1; while (n-- > 0) r *= z; return r; }
  C F(const C* z, const C* w) const { C s = 0; for (const Mon& m : mon) s += C(m.r, m.i)*ipow(z[0], m.e[0])*ipow(z[1], m.e[1])*ipow(z[2], m.e[2])*ipow(w[0], m.e[3])*ipow(w[1], m.e[4])*ipow(w[2], m.e[5]); return s; }
  static void rotp(const M3& U, const C* z, const C* w, C* a, C* b) { for (int x = 0; x < 3; ++x) { a[x] = b[x] = 0; for (int k = 0; k < 3; ++k) { a[x] += C(U.r[3*k+x], -U.i[3*k+x])*z[k]; b[x] += C(U.r[3*k+x], U.i[3*k+x])*w[k]; } } }   // U^dag z, U^T w
  static void flag(Xo& R, C* z, C* w) { C t[3]; double n = 0; for (int k = 0; k < 3; ++k) { z[k] = {R.gauss(), R.gauss()}; t[k] = {R.gauss(), R.gauss()}; n += std::norm(z[k]); } for (int k = 0; k < 3; ++k) z[k] /= std::sqrt(n);
    n = 0; for (int k = 0; k < 3; ++k) { w[k] = z[(k+1)%3]*t[(k+2)%3] - z[(k+2)%3]*t[(k+1)%3]; n += std::norm(w[k]); } for (int k = 0; k < 3; ++k) w[k] /= std::sqrt(n); }
  void build() {
    Xo R(777); const int p = sp.p, q = sp.q; auto fac = [](int n) { double f = 1; while (n > 1) f *= n--; return f; };
    C a[3], b[3]; flag(R, a, b);                                              // F = sum_h (a . h z)^p (b . conj(h) w)^q expanded in monomials
    for (int i = p; i >= 0; --i) for (int j = p-i; j >= 0; --j) for (int k = q; k >= 0; --k) for (int l = q-k; l >= 0; --l) {
      const int e[6] = {i, j, p-i-j, k, l, q-k-l}; C s = 0; for (const M3& h : H) { C t = 1; for (int c = 0; c < 3; ++c) { C u = 0, v = 0; for (int x = 0; x < 3; ++x) { u += a[x]*C(h.r[3*x+c], h.i[3*x+c]); v += b[x]*C(h.r[3*x+c], -h.i[3*x+c]); } t *= ipow(u, e[c])*ipow(v, e[3+c]); } s += t; }
      s *= fac(p)*fac(q)/(fac(e[0])*fac(e[1])*fac(e[2])*fac(e[3])*fac(e[4])*fac(e[5]))/double(H.size()); Mon m; for (int c = 0; c < 6; ++c) m.e[c] = (signed char)e[c]; m.r = s.real(); m.i = s.imag(); mon.push_back(m); }
    double mx = 0; for (auto& m : mon) mx = std::max(mx, std::hypot(m.r, m.i)); std::erase_if(mon, [&](const Mon& m) { return std::hypot(m.r, m.i) < 1e-10*mx; }); for (auto& m : mon) { m.r /= mx; m.i /= mx; }
    const int NP = 4*D; std::vector<std::array<C, 6>> P(NP); for (auto& x : P) flag(R, &x[0], &x[3]);   // pool of points; D of them are chosen by complete pivoting
    std::vector<std::vector<C>> A(2*D, std::vector<C>(NP+1)); for (auto& row : A) { const M3 U = haar(R); for (int i = 0; i < NP; ++i) { C z[3], y[3]; rotp(U, &P[i][0], &P[i][3], z, y); row[i] = F(z, y); } row[NP] = std::conj(ref(U)); }   // polynomials in z carry the conjugate irrep; the real part W is the same
    std::vector<int> pc; for (int k = 0; k < D; ++k) { int br = k, bc = 0; double bv = 0; for (int r = k; r < 2*D; ++r) for (int c = 0; c < NP; ++c) if (std::norm(A[r][c]) > bv) { bv = std::norm(A[r][c]); br = r; bc = c; }
      if (bv < 1e-20) throw std::runtime_error("rank < dim(p,q): singlet not unique?"); std::swap(A[k], A[br]); const C f = 1.0/A[k][bc]; for (C& x : A[k]) x *= f; pc.push_back(bc);
      for (int r = 0; r < 2*D; ++r) if (r != k) { const C g = A[r][bc]; if (g != 0.0) for (int c = 0; c <= NP; ++c) A[r][c] -= g*A[k][c]; } }
    for (int r = D; r < 2*D; ++r) fit = std::max(fit, std::abs(A[r][NP]));    // consistency of the overdetermined system
    for (int k = 0; k < D; ++k) { for (int x = 0; x < 6; ++x) { pz[2*x].push_back(P[pc[k]][x].real()); pz[2*x+1].push_back(P[pc[k]][x].imag()); } dr.push_back(A[k][NP].real()); di.push_back(A[k][NP].imag()); } pack(); }
  // Kernels on blocks of 4 (GNU vector types: the loops are too short for the compiler's own unrolled vector path).
  typedef double V4 __attribute__((vector_size(32)));
  static V4 v4(double x) { return V4{x, x, x, x}; }
  struct Pt { V4 z[6], w[6], dr, di; }; typedef float V8 __attribute__((vector_size(32))); static V8 v8(float x) { return V8{x, x, x, x, x, x, x, x}; }
  struct Hb { V8 r[9], i[9]; }; std::vector<Pt> pb; std::vector<Hb> hb; int nk = 0;   // nk = 3*8*blocks slots in the heatbath list (padding has weight 0)
  void pack() { pb.assign((D+3)/4, Pt{}); for (int i = 0; i < D; ++i) { Pt& b = pb[i/4]; const int l = i%4; for (int x = 0; x < 6; ++x) { b.z[x][l] = pz[x][i]; b.w[x][l] = pz[6+x][i]; } b.dr[l] = dr[i]; b.di[l] = di[i]; }
    hb.assign((nz+7)/8, Hb{}); for (int a = 0; a < 8*(int)hb.size(); ++a) { const int s = a < nz ? a : 0; for (int k = 0; k < 9; ++k) { hb[a/8].r[k][a%8] = float(hr[k][s]); hb[a/8].i[k][a%8] = float(hi[k][s]); } } nk = 24*hb.size(); find_sextic(); find_direct(); }
  // Sigma(1080): F = al(a^3+b^3+c^3) + be(a^2 b + b^2 c + c^2 a) + ga(a^2 c + b^2 a + c^2 b) + de abc with a,b,c = x^2,y^2,z^2; weights absorbed as d_i^(1/6) z_i, al scaled to 1.
  bool sextic = false; C be, ga, de; std::vector<Pt> ps;
  void find_sextic() { if (sp.p != 6 || sp.q) return; C m[7][7] = {}; for (const Mon& x : mon) m[(int)x.e[0]][(int)x.e[1]] = {x.r, x.i}; const C al = m[6][0]; if (std::abs(al) < 1e-9) return; be = m[4][2]/al; ga = m[4][0]/al; de = m[2][2]/al;
    ps = pb; for (Pt& b : ps) for (int l = 0; l < 4; ++l) { const C f = std::pow(C(b.dr[l], b.di[l])*al, 1.0/6); for (int x = 0; x < 3; ++x) { const C z = f*C(b.z[2*x][l], b.z[2*x+1][l]); b.z[2*x][l] = z.real(); b.z[2*x+1][l] = z.imag(); } }
    Xo R(99); double e = 0; for (int t = 0; t < 50; ++t) { const M3 U = haar(R); e = std::max(e, std::fabs(hop6(U) - hop_<false>(U))); } sextic = e < 1e-12; }   // used only if it reproduces the general form
  double hop6(const M3& U) const { V4 s = v4(0); const V4 br = v4(be.real()), bi = v4(be.imag()), gr = v4(ga.real()), gi = v4(ga.imag()), er = v4(de.real()), ei = v4(de.imag()); V4 ur[9], ui[9]; for (int k = 0; k < 9; ++k) { ur[k] = v4(U.r[k]); ui[k] = v4(U.i[k]); }
    for (const Pt& P : ps) { V4 a[3], b[3], c[3], d[3];                       // a+ib = z_x^2, c+id = z_x^4
      for (int x = 0; x < 3; ++x) { const V4 r = ur[x]*P.z[0] + ui[x]*P.z[1] + ur[3+x]*P.z[2] + ui[3+x]*P.z[3] + ur[6+x]*P.z[4] + ui[6+x]*P.z[5], i = ur[x]*P.z[1] - ui[x]*P.z[0] + ur[3+x]*P.z[3] - ui[3+x]*P.z[2] + ur[6+x]*P.z[5] - ui[6+x]*P.z[4];
        a[x] = r*r - i*i; b[x] = (r+r)*i; c[x] = a[x]*a[x] - b[x]*b[x]; d[x] = (a[x]+a[x])*b[x]; }
      for (int x = 0; x < 3; ++x) { const int y = (x+1)%3, z = (x+2)%3; s += c[x]*(a[x] + br*a[y] - bi*b[y] + gr*a[z] - gi*b[z]) - d[x]*(b[x] + br*b[y] + bi*a[y] + gr*b[z] + gi*a[z]); }
      const V4 u = a[0]*a[1] - b[0]*b[1], v = a[0]*b[1] + b[0]*a[1]; s += (u*a[2] - v*b[2])*er - (u*b[2] + v*a[2])*ei; }
    return s[0] + s[1] + s[2] + s[3]; }
  // Direct vectorized average of Re chi_(p,q)(hU) over the representatives (triality 0 only): cheaper than the polynomial form when q > 0.
  struct Av { V4 r[9], i[9]; }; std::vector<Av> av; V4 avlast; bool direct = false;
  void find_direct() { if (!sp.q || (sp.p - sp.q) % 3) return; av.assign((nz+3)/4, Av{}); avlast = v4(1); if (nz % 4) for (int l = nz % 4; l < 4; ++l) avlast[l] = 0;
    for (int a = 0; a < nz; ++a) for (int x = 0; x < 3; ++x) for (int k = 0; k < 3; ++k) { av[a/4].r[3*k+x][a%4] = hr[3*x+k][a]; av[a/4].i[3*k+x][a%4] = hi[3*x+k][a]; }
    Xo R(98); double e = 0; for (int t = 0; t < 50; ++t) { const M3 U = haar(R); e = std::max(e, std::fabs(hop_avg(U) - hop_<true>(U))); } direct = e < 1e-12; }
  double hop_avg(const M3& U) const { V4 ur[9], ui[9], s = v4(0); for (int k = 0; k < 9; ++k) { ur[k] = v4(U.r[k]); ui[k] = v4(U.i[k]); } const int p = sp.p, q = sp.q, n = av.size();
    for (int b = 0; b < n; ++b) { const Av& h = av[b]; V4 x = h.r[0]*ur[0] - h.i[0]*ui[0], y = h.r[0]*ui[0] + h.i[0]*ur[0];
      #pragma GCC unroll 8
      for (int k = 1; k < 9; ++k) { x = x + h.r[k]*ur[k] - h.i[k]*ui[k]; y = y + h.r[k]*ui[k] + h.i[k]*ur[k]; }
      V4 a[9], c[9]; a[0] = a[1] = v4(0); c[0] = c[1] = v4(0); a[2] = v4(1); c[2] = v4(0);    // a[n+2] + i c[n+2] = character of (n,0)
      for (int k = 3; k <= p+2; ++k) { a[k] = x*a[k-1] - y*c[k-1] - x*a[k-2] - y*c[k-2] + a[k-3]; c[k] = x*c[k-1] + y*a[k-1] - x*c[k-2] + y*a[k-2] + c[k-3]; }
      const V4 w = a[p+2]*a[q+2] + c[p+2]*c[q+2] - a[p+1]*a[q+1] - c[p+1]*c[q+1]; s += b == n-1 ? w*avlast : w; }
    return (s[0] + s[1] + s[2] + s[3])/nz; }
  double hop(const M3& U) const { return direct ? hop_avg(U) : sextic ? hop6(U) : sp.q ? hop_<true>(U) : hop_<false>(U); }
  template <bool Q> double hop_(const M3& U) const { const int p = sp.p, q = sp.q; V4 s = v4(0);
    for (const Pt& P : pb) { V4 zr[3][8], zi[3][8], wr[3][8], wi[3][8];
      for (int x = 0; x < 3; ++x) { const V4 a0 = v4(U.r[x]), a1 = v4(U.r[3+x]), a2 = v4(U.r[6+x]), b0 = v4(U.i[x]), b1 = v4(U.i[3+x]), b2 = v4(U.i[6+x]);
        zr[x][0] = wr[x][0] = v4(1); zi[x][0] = wi[x][0] = v4(0);
        zr[x][1] = a0*P.z[0] + b0*P.z[1] + a1*P.z[2] + b1*P.z[3] + a2*P.z[4] + b2*P.z[5]; zi[x][1] = a0*P.z[1] - b0*P.z[0] + a1*P.z[3] - b1*P.z[2] + a2*P.z[5] - b2*P.z[4];
        for (int k = 2; k <= p; ++k) { zr[x][k] = zr[x][k-1]*zr[x][1] - zi[x][k-1]*zi[x][1]; zi[x][k] = zr[x][k-1]*zi[x][1] + zi[x][k-1]*zr[x][1]; }
        if (Q) { wr[x][1] = a0*P.w[0] - b0*P.w[1] + a1*P.w[2] - b1*P.w[3] + a2*P.w[4] - b2*P.w[5]; wi[x][1] = a0*P.w[1] + b0*P.w[0] + a1*P.w[3] + b1*P.w[2] + a2*P.w[5] + b2*P.w[4];
          for (int k = 2; k <= q; ++k) { wr[x][k] = wr[x][k-1]*wr[x][1] - wi[x][k-1]*wi[x][1]; wi[x][k] = wr[x][k-1]*wi[x][1] + wi[x][k-1]*wr[x][1]; } } }
      V4 fr = v4(0), fi = v4(0);
      for (const Mon& m : mon) { V4 x = zr[0][m.e[0]], y = zi[0][m.e[0]], t; auto mul = [&](V4 a, V4 b) { t = x*a - y*b; y = x*b + y*a; x = t; };
        mul(zr[1][m.e[1]], zi[1][m.e[1]]); mul(zr[2][m.e[2]], zi[2][m.e[2]]); if (Q) { mul(wr[0][m.e[3]], wi[0][m.e[3]]); mul(wr[1][m.e[4]], wi[1][m.e[4]]); mul(wr[2][m.e[5]], wi[2][m.e[5]]); }
        fr += v4(m.r)*x - v4(m.i)*y; fi += v4(m.r)*y + v4(m.i)*x; }
      s += P.dr*fr - P.di*fi; }
    return s[0] + s[1] + s[2] + s[3]; }
  // Heatbath list, slot j = 24*block + 8*z + lane <-> element w^z h_(8*block+lane). out[j] = Re Tr(h X). Single precision: relative error of a probability about 1e-6;
  // the element is only a proposal inside H and the action is always updated in double precision.
  void traces(const M3& X, V8* __restrict out) const { V8 a[9], b[9]; for (int x = 0; x < 3; ++x) for (int k = 0; k < 3; ++k) { a[3*x+k] = v8(float(X.r[3*k+x])); b[3*x+k] = v8(float(X.i[3*k+x])); }
    const V8 c = v8(-0.5f), w = v8(0.8660254f);
    for (const Hb& h : hb) { V8 x = h.r[0]*a[0] - h.i[0]*b[0], y = h.r[0]*b[0] + h.i[0]*a[0];
      #pragma GCC unroll 8
      for (int k = 1; k < 9; ++k) { x = x + h.r[k]*a[k] - h.i[k]*b[k]; y = y + h.r[k]*b[k] + h.i[k]*a[k]; }
      const V8 u = c*x, v = w*y; *out++ = x; *out++ = u - v; *out++ = u + v; } }
  static V8 vexp8(V8 x) { typedef int I8 __attribute__((vector_size(32))); const V8 lo = v8(-80.f), sh = v8(12582912.f); x = x < lo ? lo : x; const V8 k0 = x*v8(1.44269504f) + sh, k = k0 - sh, r = (x - k*v8(0.693359375f)) + k*v8(2.12194440e-4f);
    V8 p = v8(1.f/5040); p = p*r + v8(1.f/720); p = p*r + v8(1.f/120); p = p*r + v8(1.f/24); p = p*r + v8(1.f/6); p = p*r + v8(0.5f); p = p*r + v8(1.f); p = p*r + v8(1.f); return p*(V8)(((I8)k0 + 127) << 23); }
  static double sum8(V8 v) { typedef float V4f __attribute__((vector_size(16))); V4f a, b; std::memcpy(&a, &v, 16); std::memcpy(&b, (const char*)&v + 16, 16); a += b; return double(a[0]) + a[1] + a[2] + a[3]; }
  // draw j with probability exp(a Re Tr(h_j X)) / sum; e = scratch of nk/8 vectors
  int draw(const M3& X, double a, V8* __restrict e, Xo& R) const { traces(X, e); const int n = nk/8; const V8 va = v8(float(a)); V8 mx = v8(-1e30f); for (int i = 0; i < n; ++i) { e[i] *= va; mx = e[i] > mx ? e[i] : mx; }
    float m0 = mx[0]; for (int l = 1; l < 8; ++l) m0 = std::max(m0, mx[l]); const V8 m = v8(m0);
    #pragma GCC unroll 3
    for (int i = 0; i < n; ++i) e[i] = vexp8(e[i] - m);
    if (nz % 8) for (int z = 0; z < 3; ++z) for (int l = nz % 8; l < 8; ++l) e[n-3+z][l] = 0;
    V8 t = v8(0); for (int i = 0; i < n; ++i) t += e[i]; double r = R()*sum8(t); int last = 0;
    for (int i = 0; i < n; ++i) { const double q = sum8(e[i]); if (r < q || i == n-1) { for (int l = 0; l < 8; ++l) if (e[i][l] > 0) { last = 8*i + l; if (r < e[i][l]) return last; r -= e[i][l]; } return last; } r -= q; }
    return last; }
  M3 elem(int j) const { const int a = 8*(j/24) + j%8, z = (j%24)/8; const C w = std::polar(1.0, 2*kPi*z/3); M3 m; for (int k = 0; k < 9; ++k) { const C x = w*C(hr[k][a], hi[k][a]); m.r[k] = x.real(); m.i[k] = x.imag(); } return m; }
};
}  // namespace gh::su3
