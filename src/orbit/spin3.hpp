#pragma once
// Real spin-3 field as a symmetric traceless rank-3 tensor. 10 components, order 000 111 222 001 002 011 112 022 122 012.
// U in SU(2) (Quat, U = w + i v.sigma) acts by R(U) on each index; R(dag(q)) in orbit_su2 is the homomorphism.
// V2(phi) = quartic, 0 on the 2T orbit (phi ~ xyz), 4/21 on the m=0 orbit; same normalization as measure/orbit_shape.hpp.
#include "orbit/orbit_su2.hpp"
namespace gh::orbit {
using S3 = std::array<double, 10>;
inline constexpr double kMul[10] = {1,1,1,3,3,3,3,3,3,6};
inline constexpr int kIdx[3][3][3] = {{{0,3,4},{3,5,9},{4,9,7}},{{3,5,9},{5,1,6},{9,6,8}},{{4,9,7},{9,6,8},{7,8,2}}};
inline constexpr int kP[6][2] = {{0,0},{1,1},{2,2},{0,1},{0,2},{1,2}}, kPr[3][3] = {{0,3,4},{3,1,5},{4,5,2}};
inline constexpr int kO[10][3] = {{0,0,0},{1,1,1},{2,2,2},{0,0,1},{0,0,2},{0,1,1},{1,1,2},{0,2,2},{1,2,2},{0,1,2}};
inline double dot(const S3& a, const S3& b) { double t = 0; for (int i = 0; i < 10; ++i) t += kMul[i]*a[i]*b[i]; return t; }
inline S3 act(const Quat& U, const S3& t) {
  const Mat3 R = rot(dag(U)); double A[6][3], B[3][6]; S3 o;
  for (int p = 0; p < 6; ++p) { const int* q = kIdx[kP[p][0]][kP[p][1]]; const double a = t[q[0]], b = t[q[1]], c = t[q[2]];
    for (int d = 0; d < 3; ++d) A[p][d] = R[d][0]*a + R[d][1]*b + R[d][2]*c; }
  for (int a = 0; a < 3; ++a) for (int p = 0; p < 6; ++p) { const int b = kP[p][0], d = kP[p][1];
    B[a][p] = R[b][0]*A[kPr[a][0]][d] + R[b][1]*A[kPr[a][1]][d] + R[b][2]*A[kPr[a][2]][d]; }
  for (int i = 0; i < 10; ++i) { const int a = kO[i][0], p = kPr[kO[i][1]][kO[i][2]]; o[i] = R[a][0]*B[0][p] + R[a][1]*B[1][p] + R[a][2]*B[2][p]; }
  return o;
}
inline double V2(const S3& t) {   // traceless part of M_ab = T_acd T_bcd, scaled to 4/21 at m=0
  double M[3][3] = {}, tr = 0, s = 0;
  for (int a = 0; a < 3; ++a) for (int b = a; b < 3; ++b) { for (int p = 0; p < 6; ++p) M[a][b] += (p < 3 ? 1 : 2)*t[kIdx[kP[p][0]][kP[p][1]][a]]*t[kIdx[kP[p][0]][kP[p][1]][b]]; }
  for (int a = 0; a < 3; ++a) tr += M[a][a];
  for (int a = 0; a < 3; ++a) for (int b = a; b < 3; ++b) { const double m = M[a][b] - (a == b ? tr/3 : 0); s += (a == b ? 1 : 2)*m*m; }
  return (25.0/14.0) * s;
}
// Frame g(phi) with D(g)xyz ~ phi when phi is near the 2T orbit. A function of phi ONLY (fixed starting vector, no memory): the jump set
// {g h g^-1} used at a site then does not depend on the link being updated, so detailed balance is exact however good the frame is.
inline Quat frame2T(const S3& f) {
  using V = std::array<double, 3>;
  auto con = [&](const V& n) { V o{}; for (int c = 0; c < 3; ++c) for (int p = 0; p < 6; ++p) { const int a = kP[p][0], b = kP[p][1]; o[c] += (p < 3 ? 1 : 2)*f[kIdx[a][b][c]]*n[a]*n[b]; } return o; };
  auto dt = [](const V& a, const V& b) { return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]; };
  auto cr = [](const V& a, const V& b) { return V{a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]}; };
  auto nm = [&](V a) { const double r = 1/std::sqrt(dt(a, a) + 1e-300); for (double& x : a) x *= r; return a; };
  V n = nm({0.31, 0.57, 0.76});                                          // tetrahedral axis 1: maximum of phi(n,n,n) by shifted power iteration
  for (int k = 0; k < 12; ++k) { const V m = con(n); n = nm({m[0]+0.35*n[0], m[1]+0.35*n[1], m[2]+0.35*n[2]}); }
  const V e1 = nm(cr(n, std::fabs(n[0]) < 0.6 ? V{1,0,0} : V{0,1,0})), e2 = cr(n, e1);
  auto cone = [&](double x) { const double c = std::cos(x)*std::sqrt(8.0)/3, s = std::sin(x)*std::sqrt(8.0)/3; const V m{c*e1[0]+s*e2[0]-n[0]/3, c*e1[1]+s*e2[1]-n[1]/3, c*e1[2]+s*e2[2]-n[2]/3}; return dt(m, con(m)); };
  const double x = std::atan2(cone(gh::kPi/6) - cone(gh::kPi/2), cone(0) - cone(gh::kPi/3))/3;
  const V a2{std::cos(x)*e1[0]+std::sin(x)*e2[0], std::cos(x)*e1[1]+std::sin(x)*e2[1], std::cos(x)*e1[2]+std::sin(x)*e2[2]}, a3 = cr(n, a2);
  const V d1 = nm({1,1,1}), d2 = nm({2,-1,-1}), d3 = cr(d1, d2);          // xyz has maxima (1,1,1), (1,-1,-1), ...
  double M[3][3]; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) M[i][j] = n[i]*d1[j] + a2[i]*d2[j] + a3[i]*d3[j];
  const double q0 = 1+M[0][0]+M[1][1]+M[2][2], q1 = 1+M[0][0]-M[1][1]-M[2][2], q2 = 1-M[0][0]+M[1][1]-M[2][2], q3 = 1-M[0][0]-M[1][1]+M[2][2];
  const double a = M[2][1]-M[1][2], b = M[0][2]-M[2][0], c = M[1][0]-M[0][1], xy = M[0][1]+M[1][0], xz = M[0][2]+M[2][0], yz = M[1][2]+M[2][1];
  Quat q = q0 >= q1 && q0 >= q2 && q0 >= q3 ? Quat{q0,a,b,c} : q1 >= q2 && q1 >= q3 ? Quat{a,q1,xy,xz} : q2 >= q3 ? Quat{b,xy,q2,yz} : Quat{c,xz,yz,q3};
  return dag(unit(q));                                                   // rot(dag(.)) is the action used by act()
}
}
