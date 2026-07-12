// SU(2) -> H string-tension measurement driver, in D=4.
//
// PHYSICS. The fundamental Wilson loop W(R,T) is the static-source confinement
// probe. We accumulate the RxT loop grid over an SU(2)+Higgs HMC ensemble and
// post-process it into:
//   - the static quark-antiquark potential V(R)  (one temporal-step effective mass),
//   - the on-diagonal Creutz ratios chi(R,R)     (area-vs-perimeter discriminator),
//   - the fundamental string tension sigma_fund   (plateau of chi(R,R)),
//   - the fundamental Polyakov loop               (center-symmetry / deconfinement),
// plus the average plaquette as a cross-check. This mirrors src/screening.cpp
// (the D=3 SU(2)->2T probe-rep template) but here in D=4 with the FUNDAMENTAL loop
// and a string tension, and reuses src/hmc_higgs_multi.cpp's exact (rep, potential,
// freezing, hot-start) setup. The lattice is CUBIC L^4: the string tension needs a
// real spatial extent, so no time/space asymmetry is imposed here.
//
//   ./build/gh_string <rep> <L> <beta> <kappa> <mu2> <couplings|auto> [ntherm nmeas nmd tau seed]
//     <rep>        = fund | adj | <Young rows e.g. 6 (=SU(2) spin-3)>[:real]
//     <couplings>  = comma list f0,f1,... (one per C2 channel) or "auto" (all f_c=1).
//   Run with just <rep> to print the channel C2 values and the required #couplings.
//
//   GH_FROZEN env (any value) -> frozen-length |phi_x|=1 scalar (hmc.frozen_phi).
//
// Build (auto-discovered, default NDIM=4 NCOL=2):  make build/gh_string
#include "hmc/gauge_higgs_hmc.hpp"
#include "hmc/gauge_link_updater.hpp"
#include "core/profile.hpp"
#include "action/scalar_invariants.hpp"
#include "measure/observables.hpp"
#include "measure/plaq_halftrace.hpp"
#include "measure/unitary_gauge_link.hpp"
#include "action/vacuum_alignment.hpp"
#include "rep/finite_subgroups.hpp"
#include "measure/creutz.hpp"
#include "measure/creutz_jack.hpp"
#include "measure/string_tension_report.hpp"
#include "rep/rep_fundamental.hpp"
#include "rep/rep_adjoint.hpp"
#include "rep/rep_general.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <sstream>
#include <vector>
#include <memory>
#include <algorithm>

using namespace gh;

static_assert(kDim == 2 || kDim == 3 || kDim == 4, "gh_string is a Wilson-loop driver");
static_assert(kN == 2, "gh_string.cpp is the SU(2)->H string-tension driver: build with NCOL=2");

static std::unique_ptr<Representation<kN>> make_rep(std::string spec) {
  if (spec == "fund") return std::make_unique<FundamentalRep<kN>>();
  if (spec == "adj")  return std::make_unique<AdjointRep<kN>>();
  bool real = false;
  const auto colon = spec.find(':');
  if (colon != std::string::npos) { real = (spec.substr(colon + 1) == "real"); spec = spec.substr(0, colon); }
  std::vector<int> rows; std::stringstream ss(spec); std::string t;
  while (std::getline(ss, t, ',')) if (!t.empty()) rows.push_back(std::atoi(t.c_str()));
  if (rows.empty()) throw std::runtime_error("bad rep spec '" + spec + "'");
  return std::make_unique<GeneralRep<kN>>(rows, real ? GeneralRep<kN>::RealType::Real : GeneralRep<kN>::RealType::Complex);
}

int main(int argc, char** argv) {
  if (argc < 2) {
    std::fprintf(stderr,
      "usage: %s <rep> <L> <beta> <kappa> <mu2> <couplings|auto> [ntherm=80 nmeas=200 nmd=24 tau=1 seed=1]\n"
      "  run with just <rep> to print the channel C2 values and the required #couplings.\n", argv[0]);
    return 1;
  }
  std::unique_ptr<Representation<kN>> rep;
  try { rep = make_rep(argv[1]); }
  catch (const std::exception& e) { std::fprintf(stderr, "rep error: %s\n", e.what()); return 1; }

  CasimirChannels<kN> ch(*rep);
  std::printf("# rep=%s d=%d  %d quartic channels (C2): ", rep->name().c_str(), rep->d, ch.n_channels());
  for (Real c : ch.lambda) std::printf("%.4g ", c);
  std::printf("\n");
  if (argc < 7) { std::printf("# provide %d couplings f_c (comma list) as arg 6 (or 'auto').\n", ch.n_channels()); return 0; }

  auto argf = [&](int i, double d) { return i < argc ? std::atof(argv[i]) : d; };
  auto argi = [&](int i, long d)   { return i < argc ? std::atol(argv[i]) : d; };
  const int  Lext   = static_cast<int>(argi(2, 8));
  const Real beta   = argf(3, 2.3);
  const Real kappa  = argf(4, 0.2);
  const Real mu2    = argf(5, 1.0);
  const int  ntherm = static_cast<int>(argi(7, 80));
  const int  nmeas  = static_cast<int>(argi(8, 200));
  const int  nmd    = static_cast<int>(argi(9, 24));
  const Real tau    = argf(10, 1.0);
  const std::uint64_t seed = static_cast<std::uint64_t>(argi(11, 1));
  // Noise-guard threshold: a loop W is unreliable if W<=0 or W < n_sigma*err(W).
  // Configurable via GH_NSIGMA (default 3).
  const Real n_sigma = (std::getenv("GH_NSIGMA") ? std::atof(std::getenv("GH_NSIGMA")) : 3.0);

  std::vector<Real> f;
  if (std::string(argv[6]) == "auto") f.assign(ch.n_channels(), 1.0);
  else { std::stringstream ss(argv[6]); std::string t; while (std::getline(ss, t, ',')) if (!t.empty()) f.push_back(std::atof(t.c_str())); }
  if (static_cast<int>(f.size()) != ch.n_channels()) {
    std::fprintf(stderr, "error: need %d couplings, got %zu\n", ch.n_channels(), f.size()); return 1;
  }
  MultiInvariantPotential<kN> pot(ch, f, mu2);

  // CUBIC L^4 lattice (string tension needs a spatial extent -> no asymmetry).
  std::array<int, kDim> L{}; for (int mu = 0; mu < kDim; ++mu) L[mu] = Lext;
  GaugeHiggsHMC<kDim, kN> hmc(L, *rep, seed);
  hmc.beta = beta; hmc.kappa = kappa; hmc.tau = tau; hmc.nmd = nmd; hmc.potential = &pot;
  // Test hook: GH_NO_LINK_CACHE disables the per-link D^(R)(U) cache (per-call fast_D path).
  // Used only to verify the cache is pure memoization (cache-on vs cache-off bit-identical).
  if (std::getenv("GH_NO_LINK_CACHE")) hmc.use_link_cache = false;
  const bool frozen = (std::getenv("GH_FROZEN") != nullptr);   // |phi_x|=1 frozen-length scalar
  hmc.frozen_phi = frozen;

  // Wilson-loop grid extent: R,T = 1..Rmax with Rmax = min(L/2, 4).
  const int Rmax = std::min(Lext / 2, 4);
  const int Rmin = 2;   // Creutz ratios / plateau require R,T >= 2

  std::printf("# D=%d SU(%d) L=%d^%d (cubic)  beta=%.3f kappa=%.3f mu2=%.3f nmd=%d  potential=multi-invariant%s\n",
              kDim, kN, Lext, kDim, beta, kappa, mu2, nmd, frozen ? "  [FROZEN |phi|=1]" : "");
  std::printf("# Wilson-loop grid R,T = 1..%d  (Rmax = min(L/2,4)); string tension plateau over R in [%d,%d]\n",
              Rmax, Rmin, Rmax);
  std::printf("# ntherm=%d nmeas=%d tau=%.2f seed=%llu\n",
              ntherm, nmeas, tau, static_cast<unsigned long long>(seed));

  if (Rmax < 1) { std::fprintf(stderr, "error: L=%d too small for any Wilson loop\n", Lext); return 1; }

  // Start config (mirrors hmc_higgs_multi): hot by default; GH_COLD -> cold.
  if (std::getenv("GH_COLD")) { hmc.U.cold(); hmc.phi.cold(1.0); }
  else { hmc.U.hot(hmc.rng, 0.8); hmc.phi.gaussian(hmc.rng, 12345, rep->real, 0.3); }
  if (frozen) hmc.normalize_phi();   // project onto |phi_x|=1 before thermalizing
  // Tunneling-capable gauge-link updater (center flip / heatbath / metro) run between
  // HMC trajectories. Default OFF (env GH_GUPD unset) -> behavior unchanged. Lets the
  // SU(2)->2T scan cross the first-order freezing barrier that local HMC cannot tunnel.
  //   GH_GUPD="ncenter,nhb,nmetro[,width,hits]"  (e.g. GH_GUPD=4,1,2,0.5,20)
  const GaugeUpdaterCfg gupd = GaugeUpdaterCfg::from_env(std::getenv("GH_GUPD"));
  // 2T group + VEV: built once if any 2T probe (GH_DUMP_LINKHIST/LINK2T/GH_MEAS_2T) OR the 2T-coset
  // jump (GH_GUPD 6th field n_coset>0) is active. Passed to run_gauge_update for move D.
  const bool meas_2T = (std::getenv("GH_MEAS_2T") != nullptr);
  const bool need_2T = std::getenv("GH_DUMP_LINKHIST") || std::getenv("GH_DUMP_LINK2T")
                       || meas_2T || gupd.n_coset > 0;
  std::vector<Cmat<kN>> G2T; DVec ugauge_vev;
  if (need_2T) {
    G2T = close_group<kN>(gens_2T());
    ugauge_vev = singlet_vev<kN>(*rep, G2T).vev;
    std::fprintf(stderr, "# unitary-gauge/2T-jump: 2T-singlet VEV (|vev|=%.4f), |2T|=%zu%s\n",
                 std::sqrt(ugauge_vev.norm2()), G2T.size(), gupd.n_coset > 0 ? " [coset-jump ON]" : "");
  }
  const std::vector<Cmat<kN>>* pG2T = need_2T ? &G2T : nullptr;
  const DVec* pVev = need_2T ? &ugauge_vev : nullptr;
  // ---- ANNEAL mode (env GH_ANNEAL=<b1,b2,...>): config-CHAINED beta ramp. hmc.beta is re-read by the
  // gauge action every trajectory, so ramping it while carrying the config tracks ONE branch adiabatically
  // through the 1st-order transition -> no cold-start wrong-well trapping. cold+descending = ordered branch;
  // hot+ascending = disordered branch. Emits a per-beta table and returns (bypasses the single-beta run).
  if (const char* an = std::getenv("GH_ANNEAL")) {
    std::vector<double> abetas;
    { std::string s(an); std::size_t p = 0;
      while (p <= s.size()) { std::size_t c = s.find(',', p);
        std::string tok = s.substr(p, c == std::string::npos ? std::string::npos : c - p);
        if (!tok.empty()) abetas.push_back(std::stod(tok));
        if (c == std::string::npos) break;
        p = c + 1; } }
    const int a_th = std::getenv("GH_ANNEAL_THERM") ? std::atoi(std::getenv("GH_ANNEAL_THERM")) : 300;
    const int a_ms = std::getenv("GH_ANNEAL_MEAS")  ? std::atoi(std::getenv("GH_ANNEAL_MEAS"))  : 800;
    long vol = 1; for (int d = 0; d < kDim; ++d) vol *= Lext;
    const long Vpl = vol * kDim * (kDim - 1) / 2;
    hmc.beta = abetas.empty() ? beta : abetas.front();
    for (int t = 0; t < ntherm; ++t) { hmc.trajectory();       // long thermalize deep in the start phase
      if (gupd.enabled) run_gauge_update<kDim, kN>(hmc, gupd, hmc.traj_count,
                                                   nullptr, nullptr, nullptr, pG2T, pVev, rep.get()); }
    std::printf("# ANNEAL kappa=%.4f start=%s  (config-chained beta ramp, therm=%d meas=%d)\n",
                static_cast<double>(kappa), std::getenv("GH_COLD") ? "cold/ordered" : "hot/disordered", a_th, a_ms);
    std::printf("# beta plaq L_link chi_plaq P_2T_abs\n"); std::fflush(stdout);
    for (double bv : abetas) {
      hmc.beta = bv;
      for (int t = 0; t < a_th; ++t) { hmc.trajectory();        // re-equilibrate at new beta (carry config)
        if (gupd.enabled) run_gauge_update<kDim, kN>(hmc, gupd, hmc.traj_count,
                                                     nullptr, nullptr, nullptr, pG2T, pVev, rep.get()); }
      Stats pl, ll, p2t;
      for (int t = 0; t < a_ms; ++t) { hmc.trajectory();
        if (gupd.enabled) run_gauge_update<kDim, kN>(hmc, gupd, hmc.traj_count,
                                                     nullptr, nullptr, nullptr, pG2T, pVev, rep.get());
        pl.add(avg_plaquette<kDim, kN>(hmc.U));
        ll.add(link_energy<kDim, kN>(hmc.phi, hmc.U, *rep));
        if (meas_2T) { Real p2, pl2;               // E1: projected-2T Polyakov -> is beta_f the 2T deconfinement?
          measure_reduced_2T<kDim, kN>(hmc.U, hmc.phi, ugauge_vev, *rep, G2T, p2, pl2); p2t.add(std::abs(pl2)); } }
      std::printf("%.4f %.6f %.6f %.6f %.6f\n", bv, pl.mean(), ll.mean(),
                  pl.susceptibility(static_cast<double>(Vpl)), meas_2T ? p2t.mean() : 0.0);
      std::fflush(stdout);
    }
    std::printf("# ANNEAL DONE\n");
    return 0;
  }
  // Optional mid-run progress lines (env GH_PROGRESS): "# PROGRESS <phase> <done>/<total>", flushed
  // ~every 2% so a monitor can render a live progress bar. Comment-prefixed -> ignored by all parsers.
  const bool progress = (std::getenv("GH_PROGRESS") != nullptr);
  const int prog_th = std::max(1, ntherm / 50), prog_ms = std::max(1, nmeas / 50);
  // Optional THERMALIZATION-trajectory dump (env GH_DUMP_THERM=<file>): record (L_link, plaq) at EVERY
  // thermalization step so a cold-vs-hot pair can be checked for genuine settling vs metastable trapping --
  // the definitive therm-vs-1st-order-coexistence test (measurement-phase data alone can't distinguish).
  // Default off -> byte-unchanged output and zero extra cost when unset.
  const char* thermdump_file = std::getenv("GH_DUMP_THERM");
  std::vector<std::pair<double, double>> therm_traj;
  if (thermdump_file) therm_traj.reserve(ntherm);
  for (int t = 0; t < ntherm; ++t) {
    hmc.trajectory();
    if (gupd.enabled) run_gauge_update<kDim, kN>(hmc, gupd, hmc.traj_count,
                                                 nullptr, nullptr, nullptr, pG2T, pVev, rep.get());
    if (thermdump_file)
      therm_traj.emplace_back(static_cast<double>(link_energy<kDim, kN>(hmc.phi, hmc.U, *rep)),
                              static_cast<double>(avg_plaquette<kDim, kN>(hmc.U)));
    if (progress && (t % prog_th == 0 || t == ntherm - 1)) {
      std::printf("# PROGRESS therm %d/%d\n", t + 1, ntherm); std::fflush(stdout); }
  }
  if (thermdump_file) {
    if (std::FILE* fp = std::fopen(thermdump_file, "w")) {
      std::fprintf(fp, "# therm-trajectory  L_link plaq  (per-step, ntherm=%d)\n", ntherm);
      for (const auto& pr : therm_traj) std::fprintf(fp, "%.6f %.6f\n", pr.first, pr.second);
      std::fclose(fp);
    }
  }

#ifdef GH_PROFILE
  // Profiling-only isolation path: run PURE MD (nmeas trajectories' worth of
  // md_evolve, no hamiltonian/measurement/accept) so the GH_PROFILE breakdown
  // is uncontaminated by observable sweeps. Enabled with GH_PROF_MDONLY=1.
  if (std::getenv("GH_PROF_MDONLY")) {
    hmc.refresh_momenta();   // populate momenta once (geometry-only; not timed-critical)
    const auto _t0 = std::chrono::steady_clock::now();
    for (int t = 0; t < nmeas; ++t) hmc.md_evolve();
    const double _wall = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - _t0).count();
    const long _steps = static_cast<long>(nmeas) * hmc.nmd;
    std::printf("\n## GH_PROF_MDONLY: %d trajectories x nmd=%d = %ld MD steps\n",
                nmeas, hmc.nmd, _steps);
    std::printf("## total MD wall = %.4f s   per-MD-step = %.4f s\n",
                _wall, _steps ? _wall / _steps : 0.0);
    GH_PROF_REPORT();
    return 0;
  }
#endif

  hmc.traj_count = 0; hmc.accept_count = 0;
  Stats plaq, Lphi, Llink, poly, poly_abs;   // poly = signed (Z2-cancels in <.>); poly_abs = |P_fund| modulus
  // F1/F2 group-IDENTITY probe (env GH_DUMP_PLAQHIST=<file>): gauge-invariant per-plaquette half-trace
  // histogram. Accumulates x=(1/2)ReTr U_pl over all plaquettes x all measurements -> collapses onto the
  // residual subgroup's half-trace spikes as the Higgs freezes. Default off (byte-unchanged when unset).
  const char* plaqhist_file = std::getenv("GH_DUMP_PLAQHIST");
  const int plaqhist_nbins = std::getenv("GH_PLAQHIST_NBINS") ? std::atoi(std::getenv("GH_PLAQHIST_NBINS")) : 400;
  std::vector<std::int64_t> plaqhist(plaqhist_file ? std::max(20, plaqhist_nbins) : 0, 0);
  // Unitary-gauge single-LINK half-trace histogram (env GH_DUMP_LINKHIST=<file>): the group-IDENTITY
  // probe that resolves at reachable kappa (see measure/unitary_gauge_link.hpp). VEV v = the 2T-singlet
  // built from finite_subgroups gens_2T. Every measurement: align phi->v per site, histogram reduced-link 1/2Tr.
  const char* linkhist_file = std::getenv("GH_DUMP_LINKHIST");
  const char* link2t_file = std::getenv("GH_DUMP_LINK2T");   // kernel-free nearest-2T-element weights
  // (meas_2T, G2T, ugauge_vev built above the thermalization loop)
  std::vector<std::int64_t> linkhist((linkhist_file) ? std::max(20, plaqhist_nbins) : 0, 0);
  std::vector<std::int64_t> l2t_counts, l2t_close;
  Stats plaq2T, poly2T, poly2T_abs;
  if (link2t_file) { l2t_counts.assign(G2T.size(), 0); l2t_close.assign(200, 0); }
  // Wilson-loop accumulators wl[R][T], R,T = 0..Rmax (index 0 unused, mirrors W[R][T]).
  std::vector<std::vector<Stats>> wl(Rmax + 1, std::vector<Stats>(Rmax + 1));
  // Higgs-rep (spin-3) Wilson loops -> V_rep(R) SCREENING: the gauge-field weak<->Higgs discriminant.
  // The probe rep IS the condensing rep (*rep): a static spin-3 charge is SCREENED by the condensate iff the
  // system is Higgsed (spin-3 = lowest tetrahedral-invariant l, so it is the smallest screened rep). Screened
  // -> perimeter law -> V_rep(R) FLAT (Higgs); unscreened -> area law -> V_rep(R) RISES (weak-coupling). The
  // FUNDAMENTAL (half-integer, center-protected) is NEVER screened -> it owns boundary #1, blind to this one.
  std::vector<std::vector<Stats>> wlR(Rmax + 1, std::vector<Stats>(Rmax + 1));

  // Blocked jackknife: aim for ~>=20 blocks; each block averages n_block
  // consecutive measurement trajectories into one full W[R][T] grid sample.
  const int target_blocks = 20;
  const int n_block  = std::max(1, nmeas / target_blocks);
  CreutzJackknife jk(Rmax);
  std::vector<std::vector<Real>> bsum(Rmax + 1, std::vector<Real>(Rmax + 1, 0.0));
  int bcount = 0;
  auto flush_block = [&]() {
    if (bcount == 0) return;
    WGrid g(Rmax + 1, std::vector<Real>(Rmax + 1, 0.0));
    for (int R = 1; R <= Rmax; ++R)
      for (int T = 1; T <= Rmax; ++T) g[R][T] = bsum[R][T] / bcount;
    jk.add_block(g);
    for (auto& row : bsum) std::fill(row.begin(), row.end(), 0.0);
    bcount = 0;
  };

  for (int t = 0; t < nmeas; ++t) {
    hmc.trajectory();
    if (gupd.enabled) run_gauge_update<kDim, kN>(hmc, gupd, hmc.traj_count,
                                                 nullptr, nullptr, nullptr, pG2T, pVev, rep.get());
    if (progress && (t % prog_ms == 0 || t == nmeas - 1)) {
      std::printf("# PROGRESS meas %d/%d\n", t + 1, nmeas); std::fflush(stdout); }
    plaq.add(avg_plaquette<kDim, kN>(hmc.U));
    if (plaqhist_file) accumulate_plaq_halftrace<kDim, kN>(hmc.U, plaqhist);
    if (linkhist_file) accumulate_link_halftrace_unitary<kDim, kN>(hmc.U, hmc.phi, ugauge_vev, *rep, linkhist);
    if (link2t_file) accumulate_link_2T_assignment<kDim, kN>(hmc.U, hmc.phi, ugauge_vev, *rep, G2T, l2t_counts, l2t_close);
    if (meas_2T) { Real p2, pl2; measure_reduced_2T<kDim, kN>(hmc.U, hmc.phi, ugauge_vev, *rep, G2T, p2, pl2);
                   plaq2T.add(p2); poly2T.add(pl2); poly2T_abs.add(std::abs(pl2)); }
    Lphi.add(higgs_length<kDim>(hmc.phi));
    Llink.add(link_energy<kDim, kN>(hmc.phi, hmc.U, *rep));
    { const Real pl = polyakov_loop<kDim, kN>(hmc.U); poly.add(pl); poly_abs.add(std::abs(pl)); }
    for (int R = 1; R <= Rmax; ++R)
      for (int T = 1; T <= Rmax; ++T) {
        wl[R][T].add(wilson_loop_fund<kDim, kN>(hmc.U, R, T));
        wlR[R][T].add(wilson_loop_spin3_su2<kDim>(hmc.U, R, T));       // Higgs-rep screening (fast Chebyshev)
      }
    // accumulate this trajectory into the current block
    for (int R = 1; R <= Rmax; ++R)
      for (int T = 1; T <= Rmax; ++T)
        bsum[R][T] += wl[R][T].x.back();
    if (++bcount == n_block) flush_block();
  }
  flush_block();   // trailing partial block (kept; it is still an unbiased grid sample)

  // Optional per-measurement (L_link, plaq) time-series dump -> first-order(bimodal)-vs-continuous(unimodal)
  // histogram + equilibration/tunneling check at the CEP candidates (env GH_DUMP_LLINK=<file>). Stats.x already
  // holds every measurement, so this is a pure write. The susceptibility alone is fooled by hot-start drift.
  if (plaqhist_file)
    dump_plaq_halftrace(plaqhist_file, plaqhist, static_cast<double>(kappa), static_cast<double>(beta));
  if (linkhist_file)
    dump_plaq_halftrace(linkhist_file, linkhist, static_cast<double>(kappa), static_cast<double>(beta));
  if (link2t_file)
    dump_link_2T_assignment<kN>(link2t_file, G2T, l2t_counts, l2t_close,
                                static_cast<double>(kappa), static_cast<double>(beta));
  if (const char* df = std::getenv("GH_DUMP_LLINK")) {
    if (std::FILE* fp = std::fopen(df, "w")) {
      std::fprintf(fp, "# L_link plaq  (per-measurement series, n=%ld)\n", static_cast<long>(Llink.x.size()));
      for (std::size_t i = 0; i < Llink.x.size(); ++i)
        std::fprintf(fp, "%.6f %.6f\n", Llink.x[i], (i < plaq.x.size() ? plaq.x[i] : 0.0));
      std::fclose(fp);
    }
  }

  // ---- shared sigma-reporting block (also used by gh_string_pt) ----
  // The whole sigma analysis (ensemble indicators -> W[R][T] grid -> Creutz ratios ->
  // chi(2,2) headline -> plateau sigma -> common-T V(R) fit -> estimator spread) lives
  // in report_string_tension(); this driver supplies the ensemble scalars it measured.
  StringReportInputs in;
  in.n_sigma    = n_sigma;
  in.n_block    = n_block;
  in.w11        = wl[1][1].mean();   // per-config grand mean (sanity vs avg_plaquette)
  in.acceptance = hmc.acceptance();
  in.plaq = &plaq; in.Lphi = &Lphi; in.Llink = &Llink; in.poly = &poly;
  // Matter (Higgs) susceptibility chi_link = V * Var(L_link): peaks at the matter-ordering
  // transition (a genuine transition grows the peak with V; a crossover does not). The peak
  // LOCATION is normalization-independent -> answers the confined+condensed transition-vs-crossover.
  // Mean matter hopping <L_link> = <Re phi^dag D(U) phi> per bond (intensive b = B/(D*vol)). This is the
  // CANONICAL truth curve b(kappa) at fixed beta that validates the 1D-B LLR a2(b): the LLR-reconstructed
  // microcanonical kappa_eff(b) must lie on this canonical kappa<->b relation (the U(1) matter axis FAILED
  // this -- a2 swung 6x around the true kappa despite a correct force).
  std::printf("L_link = %.6f +/- %.6f   (<Re phi^dag D(U) phi> per bond, n=%ld)\n",
              Llink.mean(), Llink.binned_error(), static_cast<long>(Llink.n()));
  { long nb = 1; for (int d = 0; d < kDim; ++d) nb *= Lext; nb *= kDim;   // n_bonds = vol*D
    std::printf("chi_link = %.6f   (V*Var(L_link), V=n_bonds=%ld ; Var=%.4e)\n",
                static_cast<double>(nb) * Llink.var(), nb, Llink.var()); }
  // Gauge susceptibility chi_plaq = V_plaq * Var(plaq): specific-heat peak at the gauge
  // freezing/confinement transition (primary line finder). V_plaq = vol*D(D-1)/2 = the
  // plaquette count (NOT n_bonds; the wrong V rescales the FSS peak HEIGHT, location is fine).
  { long vol = 1; for (int d = 0; d < kDim; ++d) vol *= Lext; long Vpl = vol * kDim * (kDim - 1) / 2;
    std::printf("chi_plaq = %.6f   (V_plaq*Var(plaq), V_plaq=%ld ; Var=%.4e)\n",
                static_cast<double>(Vpl) * plaq.var(), Vpl, plaq.var()); }
  // Fundamental Polyakov MODULUS |P_fund| = per-config |(1/Vsp) sum_x ReTr P_x / N|: the deconfinement
  // order parameter (the SIGNED <P> cancels by exact Z_2). Confined floor ~ O(1/sqrt(Vsp)); lift-off +
  // a chi_P peak flags deconfinement. P1 corroborator of sigma_fund (symmetric-L caveat: not a clean
  // finite-T order parameter -- report beneath sigma_fund). chi_P = Vsp*Var(|P|), Vsp = L^(D-1).
  { long vsp = 1; for (int d = 0; d < kDim - 1; ++d) vsp *= Lext;
    std::printf("P_fund_abs = %.6f +/- %.6f   chi_P = %.6f   (|P_fund| modulus deconf. order param; chi_P=Vsp*Var, Vsp=%ld)\n",
                poly_abs.mean(), poly_abs.binned_error(16), poly_abs.susceptibility(static_cast<double>(vsp)), vsp); }
  // E1: reduced-2T observables (env GH_MEAS_2T) -- the 2T gauge theory's OWN bulk transition, seen on the
  // nearest-2T-projected config. chi_plaq_2T peaks/latent-jumps at the 2T deconfinement (incl. the crossover
  // above the freezing critical endpoint); |P_2T| = Z2-center order param of the reduced 2T theory.
  if (meas_2T) {
    long vol = 1; for (int d = 0; d < kDim; ++d) vol *= Lext;
    long Vpl = vol * kDim * (kDim - 1) / 2, vsp = 1; for (int d = 0; d < kDim - 1; ++d) vsp *= Lext;
    std::printf("plaq_2T = %.6f +/- %.6f   chi_plaq_2T = %.6f   (reduced-2T avg plaquette + V_plaq*Var; V_plaq=%ld)\n",
                plaq2T.mean(), plaq2T.binned_error(16), static_cast<double>(Vpl) * plaq2T.var(), Vpl);
    std::printf("P_2T_abs = %.6f +/- %.6f   chi_P_2T = %.6f   (reduced-2T Polyakov modulus + Vsp*Var; Vsp=%ld)\n",
                poly2T_abs.mean(), poly2T_abs.binned_error(16), poly2T_abs.susceptibility(static_cast<double>(vsp)), vsp);
  }
  report_string_tension(/*label=*/"", jk, in);

  // ---- V(R) SCREENING grids: emit the FULL W[R][T] for the fundamental (boundary #1 cross-check) AND the
  //      Higgs-rep spin-3 (boundary #2 = weak<->Higgs). Post-processor (scripts/su2_vr_screening.py) fits
  //      V(R) from the T-decay + Cornell c+sigma*R-alpha/R; the spin-3 V(R) is FLAT (screened) in Higgs,
  //      RISES (unscreened) in weak-coupling. This is the U(1) V(R)-port -- the gauge-field discriminant
  //      that sigma_fund/Creutz (=0 in both deconfined phases) is blind to.
  std::printf("# Wilson grids R,T=1..%d  (Wfund=fundamental, Wrep=Higgs-rep spin-3 screening probe)\n", Rmax);
  for (int R = 1; R <= Rmax; ++R)
    for (int T = 1; T <= Rmax; ++T)
      std::printf("Wfund %d %d %.8e %.3e\n", R, T, wl[R][T].mean(), wl[R][T].binned_error(16));
  for (int R = 1; R <= Rmax; ++R)
    for (int T = 1; T <= Rmax; ++T)
      std::printf("Wrep %d %d %.8e %.3e\n", R, T, wlR[R][T].mean(), wlR[R][T].binned_error(16));
  return 0;
}
