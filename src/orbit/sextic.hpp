#pragma once
// Dynamical (6,0) Higgs for SU(3) -> Sigma(1080). phi = 28 orthonormal coefficients c_e of the sextic F(z) = sum_e c_e sqrt(6!/e!) z^e; (D(U)F)(z) = F(U^dag z).
// (this is the conjugate irrep, equivalent for the action). phi is also a symmetric state of six triplets; rho_3 = its three-body reduced density matrix on Sym^3 (dimension 10).
//   V(phi) = Tr rho_3^2 - 1/10 >= 0 for |phi| = 1: a U(1)_Phi symmetric quartic, a positive combination of the paper's channels (1,1), (2,2), (3,3) only.
//   V = 0 iff those three channels vanish, as they do at the Sigma(1080) singlet (no Sigma(1080) singlet in them).
#include "orbit/orbit_su3.hpp"
namespace gh::su3 {
struct Sextic {
  typedef std::array<C, 28> P6; int e[28][3]; double n[28]; int ix[7][7]; int e3[10][3]; double m3[10][10]; int s3[10][10];
  P6 phi0; std::vector<std::array<C, 3>> pt; std::vector<C> T;                // phi = T . (values at the 28 points)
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
    T.resize(784); for (int i = 0; i < 28; ++i) for (int q = 0; q < 28; ++q) T[28*i+q] = M[i][28+q]; }
  std::vector<C> row(const C* z) const { std::vector<C> r(28); for (int k = 0; k < 28; ++k) r[k] = n[k]*Orbit3::ipow(z[0], e[k][0])*Orbit3::ipow(z[1], e[k][1])*Orbit3::ipow(z[2], e[k][2]); return r; }
  static void normalize(P6& p) { double s = 0; for (C& x : p) s += std::norm(x); s = 1/std::sqrt(s); for (C& x : p) x *= s; }
  static C dot(const P6& a, const P6& b) { C s = 0; for (int k = 0; k < 28; ++k) s += std::conj(a[k])*b[k]; return s; }
  P6 act(const M3& U, const P6& p) const { C v[28]; P6 o; for (int i = 0; i < 28; ++i) { C z[3]; for (int x = 0; x < 3; ++x) { z[x] = 0; for (int k = 0; k < 3; ++k) z[x] += C(U.r[3*k+x], -U.i[3*k+x])*pt[i][k]; } const auto r = row(z); v[i] = 0; for (int k = 0; k < 28; ++k) v[i] += r[k]*p[k]; }
    for (int k = 0; k < 28; ++k) { o[k] = 0; for (int i = 0; i < 28; ++i) o[k] += T[28*k+i]*v[i]; } return o; }
  double V(const P6& p, P6* grad = nullptr) const {   // grad = dV/d conj(c)
    C M[10][10], r[10][10]; for (int i = 0; i < 10; ++i) for (int j = 0; j < 10; ++j) M[i][j] = m3[i][j]*p[s3[i][j]]; double s = 0;
    for (int i = 0; i < 10; ++i) for (int j = 0; j <= i; ++j) { C t = 0; for (int k = 0; k < 10; ++k) t += M[i][k]*std::conj(M[j][k]); r[i][j] = t; r[j][i] = std::conj(t); s += (i == j ? 1 : 2)*std::norm(t); }
    if (grad) { grad->fill(0); for (int i = 0; i < 10; ++i) for (int j = 0; j < 10; ++j) { C t = 0; for (int k = 0; k < 10; ++k) t += r[i][k]*M[k][j]; (*grad)[s3[i][j]] += 2*m3[i][j]*t; } } return s - 0.1; }
};
}
