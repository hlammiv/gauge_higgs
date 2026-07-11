// Gauge-invariant per-plaquette half-trace histogram: x = (1/2) Re Tr U_pl in [-1,1].
// For SU(2), x = cos(theta) where U_pl ~ diag(e^{i theta}, e^{-i theta}). The DISTRIBUTION of x
// over all plaquettes is gauge-invariant (a plaquette is a closed loop: U_pl -> Omega U_pl Omega^dag,
// trace-invariant) and matter-BLIND (no phi). This is the F1/F2 group-IDENTITY probe for SU(2)->H:
// as the Higgs freezes the links onto the residual subgroup H, x collapses onto the finite set of
// H half-trace values. 2T target: spikes at {-1,-1/2,0,+1/2,+1} with Haar weights {1,8,6,8,1}.
// Discriminators: +-1/2 present => not Q8; +-0.7071 => 2O; +-0.309/+-0.809 => 2I; +-0.866 => Dic6.
#pragma once
#include <vector>
#include <cstdio>
#include <cstdint>
#include "core/fields.hpp"

namespace gh {

// Accumulate every plaquette's x=(1/2)ReTr U_pl into `hist` (nbins over [-1,1]). Mirrors the
// avg_plaquette plaquette loop exactly; not parallelized (histogram write races) -- cheap vs a trajectory.
template <int D, int N>
void accumulate_plaq_halftrace(const GaugeField<D, N>& U, std::vector<std::int64_t>& hist) {
  const Lattice<D>& lat = *U.lat;
  const int nbins = static_cast<int>(hist.size());
  for (std::int64_t s = 0; s < lat.vol; ++s)
    for (int mu = 0; mu < D; ++mu) {
      const std::int64_t s_pmu = lat.neighbor_fwd(s, mu);
      for (int nu = mu + 1; nu < D; ++nu) {
        const std::int64_t s_pnu = lat.neighbor_fwd(s, nu);
        Cmat<N> P = U(s, mu) * U(s_pmu, nu) * U(s_pnu, mu).dagger() * U(s, nu).dagger();
        const double x = 0.5 * P.trace().real();          // = cos(theta) in [-1,1] for SU(2)
        int b = static_cast<int>((x + 1.0) * 0.5 * nbins); // map [-1,1] -> [0,nbins)
        if (b < 0) b = 0; else if (b >= nbins) b = nbins - 1;
        ++hist[b];
      }
    }
}

// Dump the accumulated histogram: bin_center  count  density. Density normalized to integrate to 1.
inline void dump_plaq_halftrace(const char* path, const std::vector<std::int64_t>& hist,
                                double kappa, double beta) {
  std::FILE* fp = std::fopen(path, "w");
  if (!fp) return;
  const int nbins = static_cast<int>(hist.size());
  std::int64_t tot = 0;
  for (std::int64_t c : hist) tot += c;
  const double dx = 2.0 / nbins;
  std::fprintf(fp, "# plaquette half-trace x=(1/2)ReTr U_pl histogram  kappa=%.4f beta=%.4f nbins=%d tot=%lld\n",
               kappa, beta, nbins, static_cast<long long>(tot));
  std::fprintf(fp, "# 2T target spikes: x in {-1,-0.5,0,+0.5,+1} weights {1,8,6,8,1}/24\n");
  std::fprintf(fp, "# x_center  count  density\n");
  for (int b = 0; b < nbins; ++b) {
    const double xc = -1.0 + (b + 0.5) * dx;
    const double dens = tot > 0 ? static_cast<double>(hist[b]) / (tot * dx) : 0.0;
    std::fprintf(fp, "%.5f %lld %.6e\n", xc, static_cast<long long>(hist[b]), dens);
  }
  std::fclose(fp);
}

}  // namespace gh
