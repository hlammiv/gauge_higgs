#pragma once
// Real spin-6 field: 13 coefficients in real spherical harmonics Y_k (scaled so that sum_k Y_k(n)^2 = 1). U acts on the function
// phi(n) = sum phi_k Y_k(n) by rotation, evaluated at 13 fixed directions. Quartics V2, V4 = |[phi phi]_J|^2 with unit Clebsch normalization
// (sum_J V_J = |phi|^4); both vanish on the 2I orbit, and f2 = f4 > 0 has 2I as its global minimum (paper: F > 0, G > -7.54 F).
#include "orbit/orbit_su2.hpp"
#include "orbit/xoshiro.hpp"
namespace gh::orbit {
using S6 = std::array<double, 13>; using V3 = std::array<double, 3>;
inline double dot(const S6& a, const S6& b) { double t = 0; for (int i = 0; i < 13; ++i) t += a[i]*b[i]; return t; }
inline S6 unit(S6 a) { const double r = 1/std::sqrt(dot(a, a)); for (double& x : a) x *= r; return a; }
// m-th derivatives of P6 times (x+iy)^m; order: m=0, (cos1, sin1), ..., (cos6, sin6)
template <class T> inline void harm6(T x, T y, T z, T* o) {
  static const double n[7] = {1, std::sqrt(2.0/42), std::sqrt(2.0/1680), std::sqrt(2.0/60480), std::sqrt(2.0/1814400), std::sqrt(2.0/39916800), std::sqrt(2.0/479001600)};
  const T s = z*z; T c = x, d = y, t;
  o[0] = (((231*s - 315)*s + 105)*s - 5)/16; t = n[1]*z*((1386*s - 1260)*s + 210)/16; o[1] = t*c; o[2] = t*d; T c2 = c*x - d*y; d = c*y + d*x; c = c2;
  t = n[2]*((6930*s - 3780)*s + 210)/16; o[3] = t*c; o[4] = t*d; c2 = c*x - d*y; d = c*y + d*x; c = c2;
  t = n[3]*z*(27720*s - 7560)/16; o[5] = t*c; o[6] = t*d; c2 = c*x - d*y; d = c*y + d*x; c = c2;
  t = n[4]*(83160*s - 7560)/16; o[7] = t*c; o[8] = t*d; c2 = c*x - d*y; d = c*y + d*x; c = c2;
  t = n[5]*z*10395; o[9] = t*c; o[10] = t*d; c2 = c*x - d*y; d = c*y + d*x; c = c2; o[11] = n[6]*10395*c; o[12] = n[6]*10395*d;
}
struct Spin6 {
  double P[3][13], Ai[13][13]; S6 ico; std::vector<V3> scan; std::vector<S6> scanY; V3 r1, r2, r3; std::vector<Quat> Hp; std::vector<double> DH;   // Hp: 60 elements mod sign
  struct Q { int a, b, c; double v; }; std::vector<Q> q2, q4;
  static V3 nm(V3 a) { const double r = 1/std::sqrt(a[0]*a[0]+a[1]*a[1]+a[2]*a[2]+1e-300); return {a[0]*r, a[1]*r, a[2]*r}; }
  static double d3(const V3& a, const V3& b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
  static V3 cr(const V3& a, const V3& b) { return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]}; }
  static S6 Y(const V3& n) { S6 o; harm6(n[0], n[1], n[2], o.data()); return o; }
  bool inv() { double M[13][26] = {}; double big = 0; for (int i = 0; i < 13; ++i) { const S6 y = Y({P[0][i], P[1][i], P[2][i]}); for (int k = 0; k < 13; ++k) M[i][k] = y[k]; M[i][13+i] = 1; }
    for (int c = 0; c < 13; ++c) { int p = c; for (int r = c; r < 13; ++r) if (std::fabs(M[r][c]) > std::fabs(M[p][c])) p = r; if (std::fabs(M[p][c]) < 1e-9) return false; std::swap(M[p], M[c]);
      const double t = 1/M[c][c]; for (double& x : M[c]) x *= t; for (int r = 0; r < 13; ++r) if (r != c) { const double f = M[r][c]; for (int k = 0; k < 26; ++k) M[r][k] -= f*M[c][k]; } }
    for (int i = 0; i < 13; ++i) for (int k = 0; k < 13; ++k) { Ai[i][k] = M[i][13+k]; big += Ai[i][k]*Ai[i][k]; } cond = big; return true; }
  double cond = 0;
  void values(const Quat& U, const S6& f, double* o) const {       // (D(U)f)(n_i) = f(R^-1 n_i)
    const Mat3 R = rot(U);                                          // rot(U) = action^-1 (see spin3.hpp)
    #pragma omp simd
    for (int i = 0; i < 13; ++i) { double y[13]; const double a = P[0][i], b = P[1][i], c = P[2][i];
      harm6(R[0][0]*a+R[0][1]*b+R[0][2]*c, R[1][0]*a+R[1][1]*b+R[1][2]*c, R[2][0]*a+R[2][1]*b+R[2][2]*c, y);
      double t = 0; for (int k = 0; k < 13; ++k) t += y[k]*f[k]; o[i] = t; } }
  S6 act(const Quat& U, const S6& f) const { double v[13]; values(U, f, v); S6 o{}; for (int i = 0; i < 13; ++i) for (int k = 0; k < 13; ++k) o[i] += Ai[i][k]*v[k]; return o; }
  S6 dual(const S6& f) const { S6 o{}; for (int i = 0; i < 13; ++i) for (int k = 0; k < 13; ++k) o[k] += f[i]*Ai[i][k]; return o; }   // dot(f, act(U,g)) = dual(f).values(U,g)
  double V(const S6& f) const { double B[14] = {}; for (const Q& q : q2) B[q.c] += q.v*f[q.a]*f[q.b]; for (const Q& q : q4) B[5+q.c] += q.v*f[q.a]*f[q.b]; double s = 0; for (double x : B) s += x*x; return s; }
  double VJ(const S6& f, int J) const { double B[9] = {}; for (const Q& q : (J == 2 ? q2 : q4)) B[q.c] += q.v*f[q.a]*f[q.b]; double s = 0; for (double x : B) s += x*x; return s; }
  Spin6() {
    Xo R(12345); double best = 1e300; double PB[3][13]; for (int t = 0; t < 3000; ++t) { for (int i = 0; i < 13; ++i) { V3 n = nm({R.gauss(), R.gauss(), R.gauss()}); for (int d = 0; d < 3; ++d) P[d][i] = n[d]; } if (inv() && cond < best) { best = cond; std::copy(&P[0][0], &P[0][0]+39, &PB[0][0]); } }
    std::copy(&PB[0][0], &PB[0][0]+39, &P[0][0]); inv();
    const Hop h(Group::I); ico = S6{}; for (auto& a : h.ax) { const S6 y = Y({a[0], a[1], a[2]}); for (int k = 0; k < 13; ++k) ico[k] += y[k]; } ico = unit(ico);
    r1 = {h.ax[0][0], h.ax[0][1], h.ax[0][2]}; V3 b{h.ax[1][0], h.ax[1][1], h.ax[1][2]}; const double c = d3(r1, b), s = c > 0 ? 1 : -1; r2 = nm({s*b[0]-s*c*r1[0], s*b[1]-s*c*r1[1], s*b[2]-s*c*r1[2]}); r3 = cr(r1, r2);
    for (int i = 0; i < 80; ++i) { const double z = 1-(2*i+1.0)/160, ph = 2.399963229728653*i, q = std::sqrt(1-z*z); scan.push_back({q*std::cos(ph), q*std::sin(ph), z}); scanY.push_back(Y(scan.back())); }   // half sphere: phi(-n)=phi(n)
    for (const Quat& q : group_elements(Group::I)) { bool dup = false; for (auto& p : Hp) dup |= std::fabs(q.w*p.w+q.x*p.x+q.y*p.y+q.z*p.z + 1) < 1e-9; if (!dup) Hp.push_back(q); }
    DH.resize(60*169); for (int i = 0; i < 60; ++i) for (int k = 0; k < 13; ++k) { S6 e{}; e[k] = 1; const S6 y = act(dag(Hp[i]), e); for (int j = 0; j < 13; ++j) DH[169*i+13*k+j] = y[j]; }
    // Clebsch tensors by exact quadrature: Gauss-Legendre in z (Newton), 40 points in phi
    constexpr int G = 14; for (int J : {2, 4}) { const int nM = 2*J+1; std::vector<double> C(nM*169, 0.0);
      for (int g = 0; g < G; ++g) { double z = std::cos(kPi*(g+0.75)/(G+0.5)), dp = 1; for (int it = 0; it < 60; ++it) { double p0 = 1, p1 = z; for (int l = 2; l <= G; ++l) { const double p2 = ((2*l-1)*z*p1-(l-1)*p0)/l; p0 = p1; p1 = p2; } dp = G*(z*p1-p0)/(z*z-1); z -= p1/dp; }
        const double w = 2/((1-z*z)*dp*dp), q = std::sqrt(1-z*z);
        for (int a = 0; a < 40; ++a) { const double ph = 2*kPi*a/40, x = q*std::cos(ph), y = q*std::sin(ph); const S6 h6 = Y({x, y, z}); double t[9]; const double r = z*z;
          if (J == 2) { t[0] = (3*r-1)/2; t[1] = z*x; t[2] = z*y; t[3] = x*x-y*y; t[4] = x*y; }
          else { t[0] = 35*r*r-30*r+3; t[1] = z*(7*r-3)*x; t[2] = z*(7*r-3)*y; t[3] = (7*r-1)*(x*x-y*y); t[4] = (7*r-1)*x*y; t[5] = z*(x*x*x-3*x*y*y); t[6] = z*(3*x*x*y-y*y*y); t[7] = x*x*x*x-6*x*x*y*y+y*y*y*y; t[8] = x*y*(x*x-y*y); }
          for (int m = 0; m < nM; ++m) for (int i = 0; i < 13; ++i) for (int k = 0; k < 13; ++k) C[169*m+13*i+k] += w*t[m]*h6[i]*h6[k]; } }
      auto& out = J == 2 ? q2 : q4; for (int m = 0; m < nM; ++m) { double s2 = 0; for (int i = 0; i < 169; ++i) s2 += C[169*m+i]*C[169*m+i]; const double sc = 1/std::sqrt(s2);
        for (int i = 0; i < 13; ++i) for (int k = i; k < 13; ++k) { const double v2 = C[169*m+13*i+k]*sc; if (std::fabs(v2) > 1e-12) out.push_back({i, k, m, i == k ? v2 : 2*v2}); } } }
  }
  Quat frame(S6 f) const {   // D(g) ico ~ +f or -f near a 2I orbit (-ico is a separate, equivalent vacuum); depends on f only (fixed scan points, no memory)
    int bi = 0; double bv = -1e300; for (int i = 0; i < 80; ++i) { const double v = dot(scanY[i], f); if (std::fabs(v) > bv) { bv = std::fabs(v); bi = i; } }
    if (dot(scanY[bi], f) < 0) for (double& x : f) x = -x;
    V3 n = scan[bi]; auto val = [&](const V3& m) { return dot(Y(m), f); };
    for (int it = 0; it < 3; ++it) { const V3 e1 = nm(cr(n, std::fabs(n[0]) < 0.6 ? V3{1,0,0} : V3{0,1,0})), e2 = cr(n, e1); const double h = 0.05;
      auto at = [&](double a, double b) { return val(nm({n[0]+a*e1[0]+b*e2[0], n[1]+a*e1[1]+b*e2[1], n[2]+a*e1[2]+b*e2[2]})); };
      const double f0 = val(n), ap = at(h,0), am = at(-h,0), bp = at(0,h), bm = at(0,-h); double ha = (ap+am-2*f0)/(h*h), hb = (bp+bm-2*f0)/(h*h); if (ha > -1) ha = -1; if (hb > -1) hb = -1;
      double da = -(ap-am)/(2*h)/ha, db = -(bp-bm)/(2*h)/hb; const double l = std::sqrt(da*da+db*db); if (l > 0.3) { da *= 0.3/l; db *= 0.3/l; }
      n = nm({n[0]+da*e1[0]+db*e2[0], n[1]+da*e1[1]+db*e2[1], n[2]+da*e1[2]+db*e2[2]}); }
    const V3 e1 = nm(cr(n, std::fabs(n[0]) < 0.6 ? V3{1,0,0} : V3{0,1,0})), e2 = cr(n, e1); double c = 0, s = 0; const double ct = 1/std::sqrt(5.0), st = 2*ct;
    for (int k = 0; k < 10; ++k) { const double x = kPi*k/5, cx = st*std::cos(x), sx = st*std::sin(x), v = val({ct*n[0]+cx*e1[0]+sx*e2[0], ct*n[1]+cx*e1[1]+sx*e2[1], ct*n[2]+cx*e1[2]+sx*e2[2]}); c += (k%2 ? -1 : 1)*v; (void)s; }
    for (int k = 0; k < 10; ++k) { const double x = kPi*(k+0.5)/5, cx = st*std::cos(x), sx = st*std::sin(x), v = val({ct*n[0]+cx*e1[0]+sx*e2[0], ct*n[1]+cx*e1[1]+sx*e2[1], ct*n[2]+cx*e1[2]+sx*e2[2]}); s += (k%2 ? -1 : 1)*v; }
    const double x = std::atan2(s, c)/5; const V3 a2{std::cos(x)*e1[0]+std::sin(x)*e2[0], std::cos(x)*e1[1]+std::sin(x)*e2[1], std::cos(x)*e1[2]+std::sin(x)*e2[2]}, a3 = cr(n, a2);
    double M[3][3]; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) M[i][j] = n[i]*r1[j] + a2[i]*r2[j] + a3[i]*r3[j];
    const double q0 = 1+M[0][0]+M[1][1]+M[2][2], q1 = 1+M[0][0]-M[1][1]-M[2][2], q2_ = 1-M[0][0]+M[1][1]-M[2][2], q3 = 1-M[0][0]-M[1][1]+M[2][2];
    const double a = M[2][1]-M[1][2], b = M[0][2]-M[2][0], cc = M[1][0]-M[0][1], xy = M[0][1]+M[1][0], xz = M[0][2]+M[2][0], yz = M[1][2]+M[2][1];
    const Quat q = q0 >= q1 && q0 >= q2_ && q0 >= q3 ? Quat{q0,a,b,cc} : q1 >= q2_ && q1 >= q3 ? Quat{a,q1,xy,xz} : q2_ >= q3 ? Quat{b,xy,q2_,yz} : Quat{cc,xz,yz,q3};
    return dag(gh::orbit::unit(q)); }
};
}
