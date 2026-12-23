#pragma once
// Dynamical (6,0) Higgs for SU(3) -> Sigma(1080). phi = 28 orthonormal coefficients c_e of the sextic F(z) = sum_e c_e sqrt(6!/e!) z^e; (D(U)F)(z) = F(U^dag z).
// (this is the conjugate irrep, equivalent for the action). phi is also a symmetric state of six triplets; rho_3 = its three-body reduced density matrix on Sym^3 (dimension 10).
//   V(phi) = Tr rho_3^2 - 1/10 >= 0 for |phi| = 1: a U(1)_Phi symmetric quartic, a positive combination of the paper's channels (1,1), (2,2), (3,3) only.
//   V = 0 iff those three channels vanish, as they do at the Sigma(1080) singlet (no Sigma(1080) singlet in them).
// Cubic invariant I3(phi) = (det[d1,d2,d3])^6 F(z1)F(z2)F(z3) / const (the only one for ternary sextics), normalized to I3(phi_0) = 1. Re I3 breaks U(1)_Phi to Z3 and gives the phase mode a mass.
#include "orbit/orbit_su3.hpp"
#include <map>
namespace gh::su3 {
struct Sextic {
  typedef std::array<C, 28> P6; int e[28][3]; double n[28]; int ix[7][7]; int e3[10][3]; double m3[10][10]; int s3[10][10];
  P6 phi0; std::vector<std::array<C, 3>> pt; struct T3 { int a, b, c; double w; }; std::vector<T3> t3; C i3n = 1; std::vector<C> T;                // phi = T . (values at the 28 points)
  explicit Sextic(const Orbit3& O) {
    auto f = [](int k) { double x = 1; while (k > 1) x *= k--; return x; }; int k = 0; for (int a = 6; a >= 0; --a) for (int b = 6-a; b >= 0; --b) { e[k][0] = a; e[k][1] = b; e[k][2] = 6-a-b; n[k] = std::sqrt(720/(f(a)*f(b)*f(6-a-b))); ix[a][b] = k++; }
    k = 0; for (int a = 3; a >= 0; --a) for (int b = 3-a; b >= 0; --b) { e3[k][0] = a; e3[k][1] = b; e3[k++][2] = 3-a-b; } auto c3 = [&](int i) { return 6/(f(e3[i][0])*f(e3[i][1])*f(e3[i][2])); };
    for (int i = 0; i < 10; ++i) for (int j = 0; j < 10; ++j) { s3[i][j] = ix[e3[i][0]+e3[j][0]][e3[i][1]+e3[j][1]]; m3[i][j] = std::sqrt(c3(i)*c3(j))/n[s3[i][j]]; }
    phi0.fill(0); for (auto& m : O.mon) { const int i = ix[(int)m.e[0]][(int)m.e[1]]; phi0[i] = C(m.r, m.i)/n[i]; } normalize(phi0);
    Xo R(4242); std::vector<std::array<C, 3>> pool(112); for (auto& p : pool) { C w[3]; Orbit3::flag(R, &p[0], w); }   // 28 well-conditioned points by pivoted elimination, then invert
    std::vector<std::vector<C>> A; for (auto& p : pool) A.push_back(row(&p[0])); auto B = A; std::vector<int> used; for (int c = 0; c < 28; ++c) { int br = -1, bc = -1; double bv = 0; for (int r = 0; r < 112; ++r) for (int q = 0; q < 28; ++q) if (std::norm(B[r][q]) > bv) { bv = std::norm(B[r][q]); br = r; bc = q; }
      used.push_back(br); const auto pr = B[br]; for (auto& r : B) { const C g = r[bc]/pr[bc]; for (int q = 0; q < 28; ++q) r[q] -= g*pr[q]; r[bc] = 0; } }
    std::vector<std::vector<C>> M(28, std::vector<C>(56, 0)); for (int i = 0; i < 28; ++i) { pt.push_back(pool[used[i]]); for (int q = 0; q < 28; ++q) M[i][q] = A[used[i]][q]; M[i][28+i] = 1; }
    for (int c = 0; c < 28; ++c) { int p = c; for (int r = c; r < 28; ++r) if (std::norm(M[r][c]) > std::norm(M[p][c])) p = r; std::swap(M[p], M[c]); const C g = 1.0/M[c][c]; for (C& x : M[c]) x *= g; for (int r = 0; r < 28; ++r) if (r != c) { const C h = M[r][c]; for (int q = 0; q < 56; ++q) M[r][q] -= h*M[c][q]; } }
    { std::map<std::array<int, 3>, double> acc; static const int pm[6][4] = {{0,1,2,1},{1,2,0,1},{2,0,1,1},{0,2,1,-1},{2,1,0,-1},{1,0,2,-1}}; int q[6];   // expand the determinant^6: q[i] copies of permutation i
      for (q[0] = 0; q[0] <= 6; ++q[0]) for (q[1] = 0; q[1] <= 6-q[0]; ++q[1]) for (q[2] = 0; q[2] <= 6-q[0]-q[1]; ++q[2]) for (q[3] = 0; q[3] <= 6-q[0]-q[1]-q[2]; ++q[3]) for (q[4] = 0; q[4] <= 6-q[0]-q[1]-q[2]-q[3]; ++q[4]) { q[5] = 6-q[0]-q[1]-q[2]-q[3]-q[4];
        double w = 720; int ex[3][3] = {}; for (int i = 0; i < 6; ++i) { w *= (pm[i][3] < 0 && q[i] % 2 ? -1 : 1)/f(q[i]); for (int k = 0; k < 3; ++k) ex[k][pm[i][k]] += q[i]; }
        std::array<int, 3> id; for (int k = 0; k < 3; ++k) { id[k] = ix[ex[k][0]][ex[k][1]]; w *= f(ex[k][0])*f(ex[k][1])*f(ex[k][2])*n[id[k]]/720; } std::sort(id.begin(), id.end()); acc[id] += w; }
      for (auto& [k, w] : acc) if (std::fabs(w) > 1e-12) t3.push_back({k[0], k[1], k[2], w}); i3n = I3(phi0); i3n = std::abs(i3n) > 1e-12 ? 1.0/i3n : C(1); }
    T.resize(784); for (int i = 0; i < 28; ++i) for (int q = 0; q < 28; ++q) T[28*i+q] = M[i][28+q]; pack(); }
  C I3(const P6& p, P6* g = nullptr) const { C s = 0; if (g) g->fill(0); for (const T3& t : t3) { s += t.w*p[t.a]*p[t.b]*p[t.c]; if (g) { (*g)[t.a] += t.w*p[t.b]*p[t.c]; (*g)[t.b] += t.w*p[t.a]*p[t.c]; (*g)[t.c] += t.w*p[t.a]*p[t.b]; } } if (g) for (C& x : *g) x *= i3n; return s*i3n; }   // g = dI3/dc
  std::vector<C> row(const C* z) const { std::vector<C> r(28); for (int k = 0; k < 28; ++k) r[k] = n[k]*Orbit3::ipow(z[0], e[k][0])*Orbit3::ipow(z[1], e[k][1])*Orbit3::ipow(z[2], e[k][2]); return r; }
  static void normalize(P6& p) { double s = 0; for (C& x : p) s += std::norm(x); s = 1/std::sqrt(s); for (C& x : p) x *= s; }
  static C dot(const P6& a, const P6& b) { C s = 0; for (int k = 0; k < 28; ++k) s += std::conj(a[k])*b[k]; return s; }
  P6 act(const M3& U, const P6& p) const { C v[28]; P6 o; for (int i = 0; i < 28; ++i) { C z[3]; for (int x = 0; x < 3; ++x) { z[x] = 0; for (int k = 0; k < 3; ++k) z[x] += C(U.r[3*k+x], -U.i[3*k+x])*pt[i][k]; } const auto r = row(z); v[i] = 0; for (int k = 0; k < 28; ++k) v[i] += r[k]*p[k]; }
    for (int k = 0; k < 28; ++k) { o[k] = 0; for (int i = 0; i < 28; ++i) o[k] += T[28*k+i]*v[i]; } return o; }
  double V(const P6& p, P6* grad = nullptr) const {   // grad = dV/d conj(c)
    C M[10][10], r[10][10]; for (int i = 0; i < 10; ++i) for (int j = 0; j < 10; ++j) M[i][j] = m3[i][j]*p[s3[i][j]]; double s = 0;
    for (int i = 0; i < 10; ++i) for (int j = 0; j <= i; ++j) { C t = 0; for (int k = 0; k < 10; ++k) t += M[i][k]*std::conj(M[j][k]); r[i][j] = t; r[j][i] = std::conj(t); s += (i == j ? 1 : 2)*std::norm(t); }
    if (grad) { grad->fill(0); for (int i = 0; i < 10; ++i) for (int j = 0; j < 10; ++j) { C t = 0; for (int k = 0; k < 10; ++k) t += r[i][k]*M[k][j]; (*grad)[s3[i][j]] += 2*m3[i][j]*t; } } return s - 0.1; }
  // ---- vectorized forms (blocks of 4), used by orbit_pot_su3; scripts/test_sextic_fast.cpp compares them with the plain ones ----
  typedef Orbit3::V4 V4; static V4 v4(double x) { return Orbit3::v4(x); } static double hs(V4 x) { return x[0]+x[1]+x[2]+x[3]; }
  struct Fast { V4 zr[7][3], zi[7][3]; std::vector<V4> Tr, Ti; V4 m3r[10][3]; } fs;                       // T by columns: Tr[7*i + block]
  struct Dual { V4 r[7], i[7]; }; struct Poly { double r[28], i[28]; };                                  // d = phi^dag T; coefficients times sqrt(6!/e!)
  void pack() { fs.Tr.resize(196); fs.Ti.resize(196); for (int i = 0; i < 28; ++i) { for (int x = 0; x < 3; ++x) { fs.zr[i/4][x][i%4] = pt[i][x].real(); fs.zi[i/4][x][i%4] = pt[i][x].imag(); } for (int k = 0; k < 28; ++k) { fs.Tr[7*i+k/4][k%4] = T[28*k+i].real(); fs.Ti[7*i+k/4][k%4] = T[28*k+i].imag(); } } }
  Poly poly(const P6& p) const { Poly q; for (int k = 0; k < 28; ++k) { q.r[k] = n[k]*p[k].real(); q.i[k] = n[k]*p[k].imag(); } return q; }
  Dual dual(const P6& p) const { Dual d; for (int i = 0; i < 28; ++i) { V4 a = v4(0), b = v4(0); for (int k = 0; k < 7; ++k) { const double* c = (const double*)&p[4*k]; const V4 r{c[0], c[2], c[4], c[6]}, m{c[1], c[3], c[5], c[7]}; a += r*fs.Tr[7*i+k] + m*fs.Ti[7*i+k]; b += r*fs.Ti[7*i+k] - m*fs.Tr[7*i+k]; } d.r[i/4][i%4] = hs(a); d.i[i/4][i%4] = hs(b); } return d; }
  // F(U^dag z) at the points of block b
  inline void val(const M3& U, const Poly& q, int b, V4& fr, V4& fi) const { V4 r[3], m[3]; for (int x = 0; x < 3; ++x) { r[x] = m[x] = v4(0); for (int k = 0; k < 3; ++k) { const V4 ur = v4(U.r[3*k+x]), ui = v4(U.i[3*k+x]); r[x] += ur*fs.zr[b][k] + ui*fs.zi[b][k]; m[x] += ur*fs.zi[b][k] - ui*fs.zr[b][k]; } }
    V4 pr[7], pi[7]; pr[0] = v4(1); pi[0] = v4(0); for (int k = 1; k < 7; ++k) { pr[k] = pr[k-1]*r[2] - pi[k-1]*m[2]; pi[k] = pr[k-1]*m[2] + pi[k-1]*r[2]; }
    fr = fi = v4(0); for (int a = 6; a >= 0; --a) { V4 br = v4(0), bi = v4(0); for (int e = 6-a; e >= 0; --e) { const int k = ix[a][e]; const V4 cr = v4(q.r[k]), ci = v4(q.i[k]), &g = pr[6-a-e], &h = pi[6-a-e]; const V4 t = br*r[1] - bi*m[1] + cr*g - ci*h; bi = br*m[1] + bi*r[1] + cr*h + ci*g; br = t; }
      const V4 t = fr*r[0] - fi*m[0] + br; fi = fr*m[0] + fi*r[0] + bi; fr = t; } }
  double hopf(const Dual& d, const M3& U, const Poly& q) const { V4 s = v4(0); for (int b = 0; b < 7; ++b) { V4 r, i; val(U, q, b, r, i); s += d.r[b]*r - d.i[b]*i; } return hs(s); }   // Re phi_x^dag D(U) phi_y
  P6 actf(const M3& U, const Poly& q) const { V4 r[7], m[7]; for (int k = 0; k < 7; ++k) r[k] = m[k] = v4(0); for (int b = 0; b < 7; ++b) { V4 fr, fi; val(U, q, b, fr, fi); for (int l = 0; l < 4; ++l) { const V4 a = v4(fr[l]), c = v4(fi[l]); const V4 *tr = &fs.Tr[7*(4*b+l)], *ti = &fs.Ti[7*(4*b+l)]; for (int k = 0; k < 7; ++k) { r[k] += tr[k]*a - ti[k]*c; m[k] += tr[k]*c + ti[k]*a; } } }
    P6 o; for (int k = 0; k < 28; ++k) o[k] = C(r[k/4][k%4], m[k/4][k%4]); return o; }
  double Vf(const P6& p) const { alignas(32) double a[10][12] = {}, b[10][12] = {}; for (int i = 0; i < 10; ++i) for (int j = 0; j < 10; ++j) { a[i][j] = m3[i][j]*p[s3[i][j]].real(); b[i][j] = m3[i][j]*p[s3[i][j]].imag(); } double s = 0;
    for (int i = 0; i < 10; ++i) for (int j = 0; j <= i; ++j) { V4 r = v4(0), t = v4(0); for (int k = 0; k < 12; k += 4) { const V4 &x = *(const V4*)&a[i][k], &y = *(const V4*)&b[i][k], &u = *(const V4*)&a[j][k], &v = *(const V4*)&b[j][k]; r += x*u + y*v; t += y*u - x*v; } const double x = hs(r), y = hs(t); s += (i == j ? 1 : 2)*(x*x + y*y); } return s - .1; }
  double ReI3(const P6& p) const { double r = 0, m = 0; for (const T3& t : t3) { const double ar = p[t.a].real(), ai = p[t.a].imag(), br = p[t.b].real(), bi = p[t.b].imag(), cr = p[t.c].real(), ci = p[t.c].imag(), x = ar*br-ai*bi, y = ar*bi+ai*br; r += t.w*(x*cr-y*ci); m += t.w*(x*ci+y*cr); } return r*i3n.real() - m*i3n.imag(); }
};
}
