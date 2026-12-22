#pragma once
// ORBIT-LOCKED SU(2)+Higgs in unitary gauge (Fradkin-Shenker with phi_x = D(g_x) phi_0):
//   S = beta sum_p (1 - 1/2 Tr U_p) - 2 kappa sum_links W(U),   W(U) = phi_0^dag D^(j)(U) phi_0,
// phi_0 = unit H-singlet of spin j. Links only: no scalar field, no HMC. kappa->inf gives H Wilson theory
// with the SAME beta. Same (beta, kappa) normalization as action/scalar_higgs.hpp at |phi|=1.
//   2T (j=3): phi_0 ~ xyz                    -> W = permanent(R)
//   2O (j=4): phi_0 ~ sum_i P4(n.e_i)        -> W ~ sum_ij P4(e_i.R e_j)
//   2I (j=6): phi_0 ~ sum_i P6(n.v_i), v = 6 icosahedral axes -> W ~ sum_ij P6(v_i.R v_j)
// (R = SO(3) image; W(1)=1; W(hU)=W(Uh)=W(U) for h in H.)
#include "core/geometry.hpp"
#include "core/rng.hpp"
#include "rep/finite_subgroups.hpp"
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace gh::orbit {

struct Quat { double w = 1, x = 0, y = 0, z = 0; };   // U = w + i(x s1 + y s2 + z s3)
inline Quat operator*(const Quat& a, const Quat& b) {
  return {a.w*b.w - a.x*b.x - a.y*b.y - a.z*b.z,
          a.w*b.x + a.x*b.w - a.y*b.z + a.z*b.y,
          a.w*b.y + a.y*b.w - a.z*b.x + a.x*b.z,
          a.w*b.z + a.z*b.w - a.x*b.y + a.y*b.x};
}
inline Quat dag(const Quat& a) { return {a.w, -a.x, -a.y, -a.z}; }
inline Quat operator+(const Quat& a, const Quat& b) { return {a.w+b.w, a.x+b.x, a.y+b.y, a.z+b.z}; }
inline double norm(const Quat& a) { return std::sqrt(a.w*a.w + a.x*a.x + a.y*a.y + a.z*a.z); }
inline Quat unit(const Quat& a) { const double r = 1.0 / norm(a); return {a.w*r, a.x*r, a.y*r, a.z*r}; }
inline Quat from_mat(const Cmat<2>& m) { return {m(0,0).real(), m(0,1).imag(), m(0,1).real(), m(0,0).imag()}; }
inline Cmat<2> to_mat(const Quat& q) {
  Cmat<2> m; m(0,0) = Complex(q.w, q.z); m(0,1) = Complex(q.y, q.x);
  m(1,0) = Complex(-q.y, q.x); m(1,1) = Complex(q.w, -q.z); return m;
}
using Mat3 = std::array<std::array<double, 3>, 3>;
inline Mat3 rot(const Quat& q) {   // orientation convention is irrelevant for W (W(R)=W(R^T))
  const double w=q.w, x=q.x, y=q.y, z=q.z;
  return {{{1-2*(y*y+z*z), 2*(x*y-w*z), 2*(x*z+w*y)},
           {2*(x*y+w*z), 1-2*(x*x+z*z), 2*(y*z-w*x)},
           {2*(x*z-w*y), 2*(y*z+w*x), 1-2*(x*x+y*y)}}};
}

enum class Group { T, O, I };
inline Group parse_group(const std::string& s) {
  if (s == "2T") return Group::T;
  if (s == "2O") return Group::O;
  if (s == "2I") return Group::I;
  throw std::runtime_error("group must be 2T, 2O or 2I");
}
inline std::vector<Quat> group_elements(Group g) {
  const auto G = close_group<2>(g == Group::T ? gens_2T() : g == Group::O ? gens_2O() : gens_2I());
  std::vector<Quat> q; for (const auto& m : G) q.push_back(from_mat(m));
  return q;
}
inline double p4(double c) { const double s = c*c; return (35*s*s - 30*s + 3) / 8; }
inline double p6(double c) { const double s = c*c; return (231*s*s*s - 315*s*s + 105*s - 5) / 16; }

struct Hop {
  Group g; std::vector<std::array<double, 3>> ax; std::vector<double> M; double inv = 1;
  explicit Hop(Group gg) : g(gg) {
    if (g == Group::I) {   // six 5-fold axes read off the actual group (elements with w = cos(pi/5))
      for (const Quat& q : group_elements(g)) if (std::fabs(q.w - 0.8090169943749475) < 1e-9) {
        const double r = 1 / std::sqrt(1 - q.w*q.w); std::array<double,3> a{q.x*r, q.y*r, q.z*r};
        bool dup = false; for (auto& b : ax) dup |= std::fabs(std::fabs(a[0]*b[0]+a[1]*b[1]+a[2]*b[2]) - 1) < 1e-6;
        if (!dup) ax.push_back(a); }
      if (ax.size() != 6) throw std::runtime_error("2I axes");
      M.resize(324); for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) M[36*(3*a+b) + 6*i+j] = ax[i][a]*ax[j][b]; }
    inv = 1 / raw(Quat{});
  }
  double operator()(const Quat& q) const { return inv * raw(q); }
  double raw(const Quat& q) const {
    const Mat3 R = rot(q);
    if (g == Group::T)
      return R[0][0]*(R[1][1]*R[2][2] + R[1][2]*R[2][1]) + R[0][1]*(R[1][0]*R[2][2] + R[1][2]*R[2][0])
           + R[0][2]*(R[1][0]*R[2][1] + R[1][1]*R[2][0]);
    double s = 0;
    if (g == Group::O) { for (auto& r : R) for (double c : r) s += p4(c); return s; }
    const double* __restrict m = M.data();   // c_k = v_i.R v_j for the 36 pairs k, vectorized
    #pragma omp simd reduction(+:s)
    for (int k = 0; k < 36; ++k)
      s += p6(R[0][0]*m[k] + R[0][1]*m[36+k] + R[0][2]*m[72+k] + R[1][0]*m[108+k] + R[1][1]*m[144+k] + R[1][2]*m[180+k]
            + R[2][0]*m[216+k] + R[2][1]*m[252+k] + R[2][2]*m[288+k]);
    return s;
  }
};

struct OrbitGauge {
  static constexpr int D = 4;
  Lattice<D> lat; std::vector<Quat> U; Hop hop; std::vector<Quat> H; Rng rng;
  double beta = 0, kappa = 0, width = 0.3; int hits = 4;
  std::uint64_t ctr = 0; double acc = 0;
  std::array<std::vector<std::int64_t>, 2> sites;

  OrbitGauge(int L, Group g, std::uint64_t seed)
      : lat(std::array<int, D>{L, L, L, L}), U(lat.vol * D), hop(g), H(group_elements(g)), rng(seed) {
    if (L % 2) throw std::runtime_error("L must be even (checkerboard)");
    for (std::int64_t s = 0; s < lat.vol; ++s) sites[lat.parity[s]].push_back(s);
  }
  Quat& link(std::int64_t s, int mu) { return U[s * D + mu]; }
  const Quat& link(std::int64_t s, int mu) const { return U[s * D + mu]; }
  Quat haar(std::uint64_t k) const {
    return unit({rng.gauss(Rng::key(k, 1)), rng.gauss(Rng::key(k, 2)), rng.gauss(Rng::key(k, 3)), rng.gauss(Rng::key(k, 4))});
  }
  void cold() { for (auto& q : U) q = Quat{}; }
  void hot() { for (std::size_t i = 0; i < U.size(); ++i) U[i] = haar(Rng::key(0xB07, i)); }
  Quat staple(std::int64_t s, int mu) const {   // plaquettes through U: sum 1/2Tr(U A)
    Quat A{0, 0, 0, 0}; const std::int64_t sp = lat.neighbor_fwd(s, mu);
    for (int nu = 0; nu < D; ++nu) if (nu != mu) {
      const std::int64_t d = lat.neighbor_bwd(s, nu);
      A = A + link(sp, nu) * dag(link(lat.neighbor_fwd(s, nu), mu)) * dag(link(s, nu))
            + dag(link(lat.neighbor_bwd(sp, nu), nu)) * dag(link(d, mu)) * link(d, nu);
    }
    return A;
  }
  // One sweep: per link, `hits` local Metropolis moves, then an exact heatbath over U -> hU, h in H (W unchanged).
  void sweep() {
    ++ctr; long nacc = 0;
    #pragma omp parallel reduction(+:nacc)
    for (int mu = 0; mu < D; ++mu) for (int p = 0; p < 2; ++p) {
      const auto& S = sites[p]; const std::int64_t n = S.size();
      #pragma omp for schedule(static)
      for (std::int64_t i = 0; i < n; ++i) {
        const std::int64_t s = S[i]; const Quat A = staple(s, mu); Quat u = link(s, mu);
        std::uint64_t k = Rng::key(ctr, s * D + mu); auto rnd = [&] { return rng.uniform(++k); };
        double e = beta * (u * A).w + 2 * kappa * hop(u);
        for (int h = 0; h < hits; ++h) {
          const Quat r = unit({1.0, width * (2*rnd()-1), width * (2*rnd()-1), width * (2*rnd()-1)});
          const Quat v = r * u; const double f = beta * (v * A).w + 2 * kappa * hop(v);
          if (std::log(rnd()) < f - e) { u = v; e = f; ++nacc; }
        }
        const Quat X = u * A; double c[128], tot = 0, m = beta * norm(X); const std::size_t nh = H.size();
        for (std::size_t a = 0; a < nh; ++a) {
          tot += std::exp(beta * (H[a].w*X.w - H[a].x*X.x - H[a].y*X.y - H[a].z*X.z) - m); c[a] = tot; }
        const double t = rnd() * tot; std::size_t a = 0; while (a + 1 < nh && c[a] < t) ++a;
        link(s, mu) = unit(H[a] * u);
      }
    }
    acc = double(nacc) / (double(hits) * U.size());
  }
  void tune() { width = std::min(2.0, std::max(0.01, width * (acc > 0.5 ? 1.05 : 0.95))); }   // thermalization only
  double plaq() const {
    double t = 0;
    #pragma omp parallel for reduction(+:t) schedule(static)
    for (std::int64_t s = 0; s < lat.vol; ++s) for (int m = 0; m < D; ++m) for (int n = m + 1; n < D; ++n)
      t += (link(s, m) * link(lat.neighbor_fwd(s, m), n) * dag(link(lat.neighbor_fwd(s, n), m)) * dag(link(s, n))).w;
    return t / lat.n_plaq();
  }
  double w_link() const {
    double t = 0;
    #pragma omp parallel for reduction(+:t) schedule(static)
    for (std::int64_t i = 0; i < (std::int64_t)U.size(); ++i) t += hop(U[i]);
    return t / U.size();
  }
};
}  // namespace gh::orbit
