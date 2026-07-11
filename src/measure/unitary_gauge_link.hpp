// Unitary-gauge single-LINK half-trace histogram: the group-IDENTITY probe that RESOLVES at
// reachable kappa (the gauge-invariant plaquette histogram washes out -- 4-link smearing).
//
// Physics. In the frozen deep-Higgs phase, phi_x = D^(R)(g_x) v (v = the H-singlet VEV, g_x in
// SU(2)/H the local matter frame). At kappa=inf the link U_mu(x) = g_x h g_{x+mu}^dag with h in H,
// so in UNITARY GAUGE (Omega(x) = g_x^{-1}, i.e. rotate phi_x -> v) the link becomes exactly
// Omega(x) U_mu(x) Omega(x+mu)^dag = h in H. A single link is ~4x LESS smeared than a plaquette
// (product of 4), so its 1/2 Tr resolves the H spikes {-1,-1/2,0,+1/2,+1 for 2T} where the
// plaquette cannot. Unitary gauge is CANONICAL (phi-defined; residual freedom = H, which preserves
// 1/2 Tr) -- not an ambiguous maximal-projection, so no Gribov/false-positive trap.
//
// Read in the H-CONFINED window (beta_f < beta < H-bulk transition): individual links spread over
// all of H there; deep in the H-deconfined phase they collapse toward +1.
#pragma once
#include <vector>
#include <cstdint>
#include <cmath>
#include "core/fields.hpp"
#include "rep/representation.hpp"
#include "group/algebra.hpp"
#include "group/sun.hpp"
#include "action/gauge_wilson.hpp"
#include "measure/observables.hpp"

namespace gh {

// Find Omega in SU(2) that rotates phi_x onto the VEV v: maximize f = Re<v, D^(R)(Omega) phi_x>
// by gradient ascent on the su(2) rotation angle. grad_a = -Im( v^dag T^a_R psi ), psi=D(Omega)phi_x.
// phi_x lies on the SU(2) orbit of v in the frozen phase, so f -> 1 in a handful of steps.
template <int N>
Cmat<N> align_to_vev(const DVec& phi_x, const DVec& v, const Representation<N>& rep,
                     int niter = 40, Real tol = 1e-7) {
  Cmat<N> Omega = Cmat<N>::identity();
  DVec psi = phi_x;
  Real eta = 1.0;
  auto fval = [&](const DVec& p) { return dot(v, p).real(); };
  Real f = fval(psi);
  for (int it = 0; it < niter; ++it) {
    AlgVec<N> grad{};
    Real gnorm2 = 0.0;
    for (int a = 0; a < n_gen<N>(); ++a) {
      const Real g = -dot(v, rep.T[a] * psi).imag();   // ascent direction component
      grad[a] = g; gnorm2 += g * g;
    }
    if (gnorm2 < tol * tol) break;
    // backtracking line search: step eta*grad, halve until f increases
    for (int bt = 0; bt < 8; ++bt) {
      AlgVec<N> step{};
      for (int a = 0; a < n_gen<N>(); ++a) step[a] = eta * grad[a];
      const Cmat<N> dOm = expi<N>(alg_to_mat<N>(step));
      const DVec psin = rep.rotate(dOm, psi);
      const Real fn = fval(psin);
      if (fn >= f) { Omega = dOm * Omega; psi = psin; f = fn; eta = std::min(1.0, eta * 1.3); break; }
      eta *= 0.5;
      if (bt == 7) { it = niter; }   // stuck -> stop
    }
  }
  return Omega;
}

// Accumulate the unitary-gauge link half-trace x=(1/2)ReTr[Omega(x) U_mu(x) Omega(x+mu)^dag] over all
// links x measurements into `hist` (nbins over [-1,1]). Aligns every site once, then transforms links.
template <int D, int N>
void accumulate_link_halftrace_unitary(const GaugeField<D, N>& U, const CVecField<D>& phi,
                                       const DVec& v, const Representation<N>& rep,
                                       std::vector<std::int64_t>& hist) {
  const Lattice<D>& lat = *U.lat;
  const int nbins = static_cast<int>(hist.size());
  std::vector<Cmat<N>> Om(lat.vol);
  #pragma omp parallel for schedule(dynamic, 64)
  for (std::int64_t s = 0; s < lat.vol; ++s)
    Om[s] = align_to_vev<N>(phi.get(s), v, rep);
  for (std::int64_t s = 0; s < lat.vol; ++s)
    for (int mu = 0; mu < D; ++mu) {
      const std::int64_t s_pmu = lat.neighbor_fwd(s, mu);
      const Cmat<N> Ur = Om[s] * U(s, mu) * Om[s_pmu].dagger();   // reduced (unitary-gauge) link
      const double x = 0.5 * Ur.trace().real();
      int b = static_cast<int>((x + 1.0) * 0.5 * nbins);
      if (b < 0) b = 0; else if (b >= nbins) b = nbins - 1;
      ++hist[b];
    }
}

// KERNEL-FREE weight extraction: classify each reduced link to its NEAREST 2T element (full-matrix,
// argmax_g ReTr(g^dag U_red) = min ||g - U_red||), count -> the 24-element multiplicity directly. The
// trace histogram collapses the 6 elements at 1/2Tr=0 and the 8 at +-1/2 onto single points and needs a
// deconvolution kernel; the full-matrix assignment separates them (they are ~60-90deg apart in SU(2)),
// so misassignment needs a coset fluctuation > ~30deg (rare at kappa>=8) and is directly measured by the
// `closeness` histogram = max_g ReTr(g^dag U_red)/N in [-1,1] (=1 iff exactly on a 2T element = the
// empirical localization / data-driven kernel). counts[g] over the 24 elements; closeness over nclose bins.
template <int D, int N>
void accumulate_link_2T_assignment(const GaugeField<D, N>& U, const CVecField<D>& phi,
                                   const DVec& v, const Representation<N>& rep,
                                   const std::vector<Cmat<N>>& G2T,
                                   std::vector<std::int64_t>& counts,
                                   std::vector<std::int64_t>& closeness) {
  const Lattice<D>& lat = *U.lat;
  const int ng = static_cast<int>(G2T.size());
  const int ncl = static_cast<int>(closeness.size());
  std::vector<Cmat<N>> Om(lat.vol);
  #pragma omp parallel for schedule(dynamic, 64)
  for (std::int64_t s = 0; s < lat.vol; ++s)
    Om[s] = align_to_vev<N>(phi.get(s), v, rep);
  for (std::int64_t s = 0; s < lat.vol; ++s)
    for (int mu = 0; mu < D; ++mu) {
      const std::int64_t s_pmu = lat.neighbor_fwd(s, mu);
      const Cmat<N> Ur = Om[s] * U(s, mu) * Om[s_pmu].dagger();
      int best = 0; double bestv = -1e30;
      for (int g = 0; g < ng; ++g) {
        const double d = (G2T[g].dagger() * Ur).trace().real();   // ReTr(g^dag U_red)
        if (d > bestv) { bestv = d; best = g; }
      }
      ++counts[best];
      const double cl = bestv / static_cast<double>(N);           // in [-1,1]; =1 if exactly on g
      int cb = static_cast<int>((cl + 1.0) * 0.5 * ncl);
      if (cb < 0) cb = 0; else if (cb >= ncl) cb = ncl - 1;
      ++closeness[cb];
    }
}

// Dump the 24-element assignment counts (with each element's 1/2Tr) + the closeness histogram.
template <int N>
void dump_link_2T_assignment(const char* path, const std::vector<Cmat<N>>& G2T,
                             const std::vector<std::int64_t>& counts,
                             const std::vector<std::int64_t>& closeness, double kappa, double beta) {
  std::FILE* fp = std::fopen(path, "w");
  if (!fp) return;
  std::int64_t tot = 0; for (auto c : counts) tot += c;
  std::fprintf(fp, "# 2T-assignment counts (kernel-free weights)  kappa=%.4f beta=%.4f tot=%lld ng=%d\n",
               kappa, beta, static_cast<long long>(tot), static_cast<int>(G2T.size()));
  std::fprintf(fp, "# g_index  halfTr(g)  count  frac\n");
  for (std::size_t g = 0; g < G2T.size(); ++g)
    std::fprintf(fp, "%zu %.4f %lld %.6e\n", g, 0.5 * G2T[g].trace().real(),
                 static_cast<long long>(counts[g]), tot ? (double)counts[g] / tot : 0.0);
  std::int64_t tc = 0; for (auto c : closeness) tc += c;
  const int ncl = static_cast<int>(closeness.size());
  std::fprintf(fp, "# closeness histogram (max_g ReTr(g^dag U)/N): center count density\n");
  for (int b = 0; b < ncl; ++b) {
    const double xc = -1.0 + (b + 0.5) * (2.0 / ncl);
    std::fprintf(fp, "# CL %.5f %lld %.6e\n", xc, static_cast<long long>(closeness[b]),
                 tc ? (double)closeness[b] / (tc * (2.0 / ncl)) : 0.0);
  }
  std::fclose(fp);
}

// E1 -- REDUCED-2T OBSERVABLES. Project every link to its nearest 2T element (in unitary gauge),
// build the projected 2T gauge configuration, and measure ITS plaquette + Polyakov loop. This is the
// 2T gauge theory's OWN order parameter -- it sees the 2T deconfinement (bulk ordering of the already-
// localized links), INCLUDING above the freezing critical endpoint where the transition is a crossover
// that the full-SU(2) chi_plaq is blind to. The projected plaquette 1/2Tr is 2T-residual-gauge-invariant
// (Omega telescopes; residual 2T conjugation preserves the trace), so plaq2T and poly2T are well defined.
// Returns per-config scalars; the driver accumulates them into Stats -> chi_plaq_2T = V*Var(plaq2T), |P_2T|.
template <int D, int N>
void measure_reduced_2T(const GaugeField<D, N>& U, const CVecField<D>& phi,
                        const DVec& v, const Representation<N>& rep,
                        const std::vector<Cmat<N>>& G2T, Real& plaq2T, Real& poly2T) {
  const Lattice<D>& lat = *U.lat;
  const int ng = static_cast<int>(G2T.size());
  std::vector<Cmat<N>> Om(lat.vol);
  #pragma omp parallel for schedule(dynamic, 64)
  for (std::int64_t s = 0; s < lat.vol; ++s)
    Om[s] = align_to_vev<N>(phi.get(s), v, rep);
  GaugeField<D, N> Uproj(lat);
  #pragma omp parallel for schedule(static)
  for (std::int64_t s = 0; s < lat.vol; ++s)
    for (int mu = 0; mu < D; ++mu) {
      const Cmat<N> Ur = Om[s] * U(s, mu) * Om[lat.neighbor_fwd(s, mu)].dagger();
      int best = 0; double bestv = -1e30;
      for (int g = 0; g < ng; ++g) {
        const double d = (G2T[g].dagger() * Ur).trace().real();
        if (d > bestv) { bestv = d; best = g; }
      }
      Uproj(s, mu) = G2T[best];   // nearest 2T element = the reduced 2T link
    }
  plaq2T = avg_plaquette<D, N>(Uproj);
  poly2T = polyakov_loop<D, N>(Uproj);
}

}  // namespace gh
