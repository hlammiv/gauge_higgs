// SU(N)+frozen-Higgs LLR (density-of-states) driver, 1D-A scheme -- locates the precise first-order
// gauge-freezing beta_f(kappa) that HMC cannot tunnel (wide hysteresis loop). REUSES GaugeHiggsHMC
// (src/hmc/llr_hmc.hpp) so all the validated dynamics carry over; this just tiles the bistable gauge
// energy A = sum_pl(1-(1/N)ReTrU_pl) into windows, RM-solves a1(A0)=d ln rho/dA per window, and prints
// the a1(e) curve (e=A/n_plaq=1-avg_plaq). Maxwell equal-area on a1(e) -> beta_f (scripts/su2_llr_betaf.py).
//
//   ./build/su2_llr <rep> <L> <kappa> <mu2> <couplings> [e_lo e_hi ncells hwfrac K NRM tau nmd ndrive seed]
//   FROZEN |phi|=1 via env GH_FROZEN=1 (recommended); GH_GUPD center-flip honored inside each trajectory
//   only if set (usually OFF for LLR -- the window already crosses the barrier).
#include "hmc/gauge_higgs_hmc.hpp"
#include "hmc/llr_hmc.hpp"
#include "action/scalar_invariants.hpp"
#include "measure/observables.hpp"
#include "rep/rep_fundamental.hpp"
#include "rep/rep_adjoint.hpp"
#include "rep/rep_general.hpp"
#include "rep/finite_subgroups.hpp"      // close_group, gens_2T (2T group for the GH_LLR_COSET jump)
#include "action/vacuum_alignment.hpp"   // singlet_vev (2T-singlet VEV for the coset jump)
#include <cstdio>
#include <cstdlib>
#include <string>
#include <sstream>
#include <vector>
#include <memory>
#include <algorithm>

using namespace gh;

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
  if (argc < 6) {
    std::fprintf(stderr,
      "usage: %s <rep> <L> <kappa> <mu2> <couplings|auto> "
      "[e_lo=0.08 e_hi=0.46 ncells=20 hwfrac=0.65 K=40 NRM=40 tau=0.5 nmd=12 ndrive=60 seed=1]\n"
      "  e = A/n_plaq = 1 - avg_plaquette (action density); tile e in [e_lo,e_hi] across the bistability.\n",
      argv[0]);
    return 1;
  }
  std::unique_ptr<Representation<kN>> rep;
  try { rep = make_rep(argv[1]); }
  catch (const std::exception& e) { std::fprintf(stderr, "rep error: %s\n", e.what()); return 1; }

  CasimirChannels<kN> ch(*rep);
  auto argf = [&](int i, double d) { return i < argc ? std::atof(argv[i]) : d; };
  auto argi = [&](int i, long d)   { return i < argc ? std::atol(argv[i]) : d; };
  const int  Lext  = static_cast<int>(argi(2, 8));
  const Real kappa = argf(3, 1.0);
  const Real mu2   = argf(4, 0.113);
  // couplings (arg 6)
  std::vector<Real> f;
  if (std::string(argv[5]) == "auto") f.assign(ch.n_channels(), 1.0);
  else { std::stringstream ss(argv[5]); std::string t; while (std::getline(ss, t, ',')) if (!t.empty()) f.push_back(std::atof(t.c_str())); }
  if (static_cast<int>(f.size()) != ch.n_channels()) {
    std::fprintf(stderr, "error: need %d couplings, got %zu\n", ch.n_channels(), f.size()); return 1;
  }
  const Real e_lo   = argf(6, 0.08);
  const Real e_hi   = argf(7, 0.46);
  const int  ncells = static_cast<int>(argi(8, 20));
  const Real hwfrac = argf(9, 0.65);
  const int  K      = static_cast<int>(argi(10, 40));
  const int  NRM    = static_cast<int>(argi(11, 40));
  const Real tau    = argf(12, 0.5);
  const int  nmd    = static_cast<int>(argi(13, 20));     // cold start needs >=20 at kappa~6, more at 8
  const int  nseed  = static_cast<int>(argi(14, 40));
  const Real lwfrac = argf(15, 8.0);                       // restraint stiffness s: lw = s/hw^2
  const std::uint64_t seed = static_cast<std::uint64_t>(argi(16, 1));
  const bool baxis = (std::getenv("GH_LLR_BAXIS") != nullptr);       // 1D-B: window matter B, scan kappa
  const bool twod  = (std::getenv("GH_LLR_2D") != nullptr);          // 2D joint rho(A,B): A-column at fixed b0
  const Real beta_phys = argf(17, 2.18);                             // (B-axis) FIXED physical beta
  const Real b0_2d = argf(17, 0.72);                                 // (2D) fixed matter hopping b0 of the column
  const Real hwBfrac = std::getenv("GH_LLR_HWB") ? std::atof(std::getenv("GH_LLR_HWB")) : 0.06;  // (2D) B half-window in b
  const int  Kfloor = static_cast<int>(argi(baxis ? 20 : 19, 8));    // tau-adaptive K floor (item 1)
  const bool adaptiveK = (std::getenv("GH_LLR_FIXEDK") == nullptr);  // GH_LLR_FIXEDK=1 -> fixed K (gate ref)

  MultiInvariantPotential<kN> pot(ch, f, mu2);
  std::array<int, kDim> L{}; for (int mu = 0; mu < kDim; ++mu) L[mu] = Lext;
  GaugeHiggsHMC<kDim, kN> hmc(L, *rep, seed);
  hmc.kappa = kappa; hmc.tau = tau; hmc.nmd = nmd; hmc.potential = &pot;
  const bool frozen = (std::getenv("GH_FROZEN") != nullptr);
  hmc.frozen_phi = frozen;
  // GH_LLR_SWAPSEED: texture-pinning falsifier (gates plan step 1). Swap ONLY the starting
  // configuration of the two annealing passes (ascending pass starts DISORDERED, descending
  // starts ORDERED); the a1 seed interpolation is untouched. If per-cell a1 is a property of
  // the sampled window (physics), results are unchanged; if it is conditional on the carried
  // gauge texture (seam artifact), a1 and the composite beta_f shift by the dedup band.
  const bool swapseed = (std::getenv("GH_LLR_SWAPSEED") != nullptr);

  const double nplaq = static_cast<double>(hmc.lat.n_plaq());
  const double nbond = static_cast<double>(kDim) * static_cast<double>(hmc.lat.vol);  // # matter bonds
  const double tilenorm = baxis ? nbond : nplaq;                                      // intensive<->extensive
  const std::string axfix = baxis ? ("beta=" + std::to_string(beta_phys))
                                  : ("kappa=" + std::to_string(kappa));
  std::printf("# SU(%d)->rep=%s d=%d LLR(%s)  D=%d L=%d^%d %s mu2=%.3f%s\n",
              kN, rep->name().c_str(), rep->d, baxis ? "1D-B" : "1D-A", kDim, Lext, kDim,
              axfix.c_str(), mu2, frozen ? " [FROZEN |phi|=1]" : "");
  const Real de = (ncells > 1) ? (e_hi - e_lo) / (ncells - 1) : 0.0;
  const Real hw_e = hwfrac * (de > 0 ? de : (e_hi - e_lo));
  const Real hw = hw_e * tilenorm;               // cell half-width in extensive A (1D-A) or B (1D-B)
  const Real lw = lwfrac / (hw * hw);            // Gaussian restraint stiffness (lw>lnrho'' stabilizes loop)

  std::printf("# n_tile=%.0f  %s in [%.3f,%.3f] ncells=%d hwfrac=%.2f lwfrac=%.1f K=%d NRM=%d tau=%.2f nmd=%d nseed=%d seed=%llu\n",
              tilenorm, baxis ? "b" : "e", e_lo, e_hi, ncells, hwfrac, lwfrac, K, NRM, tau, nmd, nseed, (unsigned long long)seed);
  if (baxis)
    std::printf("# columns: b0  B0  a2(eff_kappa)  acc_matter  resid_b  meanB  avg_plaq  L_link  side(0=cold/ordered,1=hot/disord)\n");
  else
    std::printf("# columns: e0  A0  a1(beta_slope)  acc_hmc  resid_e  meanE  avg_plaq  L_link  side(0=cold/ordered,1=hot/disord)  Kused(==Kmax=>tau capped)\n");
  std::printf("# TWO-SIDED annealing: cold pass ascends e from the ordered end, hot pass descends from the\n");
  std::printf("# disordered end; each cell seeded from its STABLE side so the restraint only interpolates\n");
  std::printf("# the unstable middle. Filter cells by small resid_e in the post-processor.\n");
  if (swapseed)
    std::printf("# SWAPSEED ON: ascending pass starts DISORDERED, descending pass starts ORDERED "
                "(opposite-texture seeding; a1 seed line unchanged)\n");

  LLRWindow<kDim, kN> llr(hmc);
  // SEAM FIX (1D-A): per-cell matter equilibration. GH_LLR_MEQUIL = # broad sphere-Metropolis sweeps on phi
  // after windowing A, so the matter relaxes to its conditional equilibrium (nulls the NRM-dependent beta_f
  // seam from wrong-basin carried matter in gap cells). GH_LLR_MEQUIL_W = broad-move width.
  if (const char* s = std::getenv("GH_LLR_MEQUIL"))   llr.n_mequil = std::max(0, std::atoi(s));
  if (const char* s = std::getenv("GH_LLR_MEQUIL_W")) llr.mequil_w = std::atof(s);
  if (llr.n_mequil) std::printf("# SEAM FIX: per-cell matter equilibration = %d broad sweeps (w=%.3f) after A-windowing\n",
                                llr.n_mequil, llr.mequil_w);
  // SEAM FIX #2 (GH_LLR_COSET=n): n nonlocal 2T-coset sweeps per heatbath trajectory. Builds the |2T|=24
  // group and its singlet VEV once; the jump makes the barrier gap cells ergodic (see llr_hmc.hpp). Declared
  // in main() scope so the pointers handed to llr stay valid through the cell loop. Heatbath path only.
  std::vector<Cmat<kN>> G2T; DVec coset_vev;
  if (const char* s = std::getenv("GH_LLR_COSET")) {
    llr.n_coset = std::max(0, std::atoi(s));
    if (llr.n_coset) {
      G2T = close_group<kN>(gens_2T());
      coset_vev = singlet_vev<kN>(*rep, G2T).vev;
      llr.coset_G = &G2T; llr.coset_vev = &coset_vev;
      std::printf("# SEAM FIX #2: %d 2T-COSET sweeps/traj (|2T|=%zu, |singlet_vev|=%.4f) -- nonlocal "
                  "barrier-interior mixer\n", llr.n_coset, G2T.size(), std::sqrt(coset_vev.norm2()));
    }
  }
  // SLAB-FLIP barrier crosser (GH_LLR_SLABFLIP=n attempts/traj, GH_LLR_SLABW=width): order-parameter-preserving
  // collective move (rotate a spatial slab's crossing-links by one coherent SU(2)). Empirical test of whether a
  // collective move can cross the L=6 strong-first-order barrier. Prints mean acceptance in the footer.
  if (const char* s = std::getenv("GH_LLR_SLABFLIP")) llr.n_slab = std::max(0, std::atoi(s));
  if (const char* s = std::getenv("GH_LLR_SLABW"))    llr.slab_w = std::atof(s);
  if (llr.n_slab) std::printf("# SLAB-FLIP barrier crosser: %d attempts/traj, width=%.2f (order-parameter-preserving)\n",
                              llr.n_slab, llr.slab_w);
  if (baxis) {                                     // 1D-B: window matter B at FIXED beta (forces heatbath+hardwin)
    llr.baxis = true; llr.beta_phys = beta_phys;
    llr.use_heatbath = true; llr.hard_window = true; hmc.beta = beta_phys;
    if (const char* s = std::getenv("GH_LLR_MBSTEP")) llr.mb_step = std::atof(s);  // local-matter geodesic step
    if (const char* s = std::getenv("GH_LLR_NMLOC"))  llr.n_mloc  = std::atoi(s);  // local-matter sweeps/traj
    std::printf("# 1D-B PATH ON: window matter hopping B at FIXED beta=%.4f; a2 = effective kappa; gauge "
                "rides at beta (spectator). 3b local-matter pass: mb_step0=%.3f n_mloc=%d (adaptive). "
                "Maxwell-equal-weight(a2(b)) -> kappa_f.\n", beta_phys, llr.mb_step, llr.n_mloc);
  } else if (std::getenv("GH_LLR_HEATBATH")) {     // local SU(2) gauge sweep + scalar-only HMC (no gauge MD)
    llr.use_heatbath = true;
    std::printf("# HEATBATH path ON: local SU(2) gauge Metropolis (width=%.2f hits=%d) + scalar-only HMC\n",
                llr.hb_width, llr.hb_nhit);
    if (std::getenv("GH_LLR_HARDWIN")) {           // hard reflective A-window (confines the unstable back-bend)
      llr.hard_window = true;
      std::printf("# HARD WINDOW ON: reject moves leaving [A0-hw,A0+hw], in-window weight exp(-a1*dA); "
                  "greedy driveIn seeding (replaces the soft (lw/2)(A-A0)^2 restraint)\n");
    }
  }
  const int nmid = ncells / 2;
  const int overlap = 2;                          // both passes penetrate the middle by this many cells

  struct Row { Real e0, A0, a1, accH, resid, meanA, avgpl, llink; int side; int Kused; };
  std::vector<Row> rows;
  auto emit = [&](const Row& r) {                 // SAME divided format as the sorted footer + Kused (col 10):
    std::printf("%.4f %.1f %.5f %.3f %.4g %.5f %.5f %.5f %d %d\n",   // Kused==Kmax => tau capped the RM window
                r.e0, r.A0, r.a1, r.accH, r.resid / tilenorm, r.meanA / tilenorm, r.avgpl, r.llink, r.side, r.Kused);
  };
  // Per-pass bracket a1: cold starts ABOVE beta_f (ordered branch slope ~3.0), hot BELOW (disordered ~1.8).
  const Real a1_cold = argf(17, 3.0), a1_hot = argf(18, 1.8);
  auto run_cell = [&](int i, Real& a1g, int side) {
    const Real e0 = e_lo + i * de, A0 = e0 * nplaq;
    // HARD-WINDOW seeding: the RM signal saturates at +-hw so a1 crawls from a far bracket. Seed each cell
    // by linear interpolation between the ordered (a1_cold) and disordered (a1_hot) branch slopes -> the
    // gap cells start NEAR their true a1(A0) (~0.1 away, not ~0.7), so the RM converges in O(NRM) iters.
    // Soft path keeps the threaded warm-start (its unsaturated signal already converges fast).
    Real a1seed = a1g;
    if (llr.hard_window && ncells > 1)
      a1seed = a1_cold + (a1_hot - a1_cold) * (e0 - e_lo) / (e_hi - e_lo);
    llr.seed(a1seed, A0, lw, hw, kappa, nseed);
    double accH = 0, resid = 0, meanA = 0; int Kused = 0;
    const Real a1 = llr.rm_solve(A0, hw, lw, a1seed, kappa, K, NRM, Kfloor, adaptiveK,
                                 &accH, &resid, &meanA, &Kused);   // K=Kmax; tau-adaptive in-RM (item 1)
    a1g = a1;
    Row r{e0, A0, a1, (Real)accH, (Real)resid, (Real)meanA,
          avg_plaquette<kDim, kN>(hmc.U), link_energy<kDim, kN>(hmc.phi, hmc.U, *rep), side, Kused};
    rows.push_back(r);
    emit(r); std::fflush(stdout);                 // per-cell flush: crash/timeout recovery + live monitoring
  };

  // 1D-B per-cell: a2 is an EFFECTIVE kappa. Bracket: ordered (high-b, frozen) end = a2_cold (large kappa),
  // disordered (low-b) end = a2_hot (small kappa); interp the seed in b so each gap cell starts near its true
  // a2(b). e_lo/e_hi/de are reused as the b (=L_link) tiling; tilenorm = nbond. side: 0=cold/high-b, 1=hot/low-b.
  const Real a2_cold = argf(18, 8.0), a2_hot = argf(19, 2.0);
  auto run_cellB = [&](int i, Real& a2g, int side) {
    const Real b0 = e_lo + i * de, B0 = b0 * tilenorm;
    Real a2seed = a2_hot + (a2_cold - a2_hot) * (b0 - e_lo) / (e_hi - e_lo);  // low-b->a2_hot, high-b->a2_cold
    llr.seed(a2seed, B0, lw, hw, kappa, nseed, /*baxis=*/true);
    double accM = 0, resid = 0, meanB = 0; int Kused = 0;
    const Real a2 = llr.rm_solve(B0, hw, lw, a2seed, kappa, K, NRM, Kfloor, adaptiveK,
                                 &accM, &resid, &meanB, &Kused, /*baxis=*/true);
    a2g = a2;
    Row r{b0, B0, a2, (Real)accM, (Real)resid, (Real)meanB,
          avg_plaquette<kDim, kN>(hmc.U), link_energy<kDim, kN>(hmc.phi, hmc.U, *rep), side, Kused};
    rows.push_back(r);
    emit(r); std::fflush(stdout);
  };

  // 2D per-cell: window A at e0 (column) AND B at the fixed b0 jointly. a1 reconstructs the gauge slope
  // dlnrho/dA at fixed B=b0 (-> equal-area beta_f), a2 the matter slope; resid_b must stay << hwB (the matter
  // move holds the box, the test the U(1) E2-axis FAILED). a1 warm-starts per cell; a2 carries kappa forward.
  const Real B0_2d = b0_2d * nbond, hwB_2d = hwBfrac * nbond;
  auto run_cell2d = [&](int i, Real& a1g, Real& a2g, int side) {
    const Real e0 = e_lo + i * de, A0 = e0 * nplaq;
    Real a1seed = a1_cold + (a1_hot - a1_cold) * (e0 - e_lo) / (e_hi - e_lo);
    llr.seed_2d(a1seed, a2g, A0, hw, B0_2d, hwB_2d, nseed);
    double accM = 0, residA = 0, residB = 0, meanA = 0, meanB = 0; int Kused = 0; Real a2 = a2g;
    const Real a1 = llr.rm_solve_2d(A0, hw, B0_2d, hwB_2d, a1seed, a2g, K, NRM, Kfloor, adaptiveK,
                                    &a2, &accM, &residA, &residB, &meanA, &meanB, &Kused);
    a1g = a1; a2g = a2;
    std::printf("%.4f %.1f %.4f %.1f %.5f %.5f %.3f %.4g %.4g %.5f %.5f %.5f %d\n",
                e0, A0, b0_2d, B0_2d, a1, a2, accM, residA / nplaq, residB / nbond,
                meanA / nplaq, meanB / nbond, avg_plaquette<kDim, kN>(hmc.U), side);
    std::fflush(stdout);
  };

  if (twod) {
    std::printf("# 2D PATH ON: joint rho(A,B); A-column at FIXED b0=%.4f (B0=%.1f, hwB=+-%.3f in b); "
                "a1=gauge tilt (->beta_f), a2=matter tilt (~kappa). resid_b must stay << hwB (matter box held).\n",
                b0_2d, B0_2d, hwBfrac);
    std::printf("# columns: e0 A0 b0 B0 a1 a2(eff_kappa) acc_matter resid_e resid_b meanE meanB plaq side\n");
    hmc.U.cold(); hmc.phi.cold(1.0); if (frozen) hmc.normalize_phi();          // pass A: ordered gauge, ascend e
    { Real a1g = a1_cold, a2g = kappa; for (int i = 0; i <= std::min(ncells - 1, nmid + overlap); ++i) run_cell2d(i, a1g, a2g, 0); }
    hmc.U.hot(hmc.rng, 0.8); hmc.phi.gaussian(hmc.rng, 12345, rep->real, 0.3); if (frozen) hmc.normalize_phi();  // pass B: disordered, descend
    { Real a1g = a1_hot, a2g = kappa; for (int i = ncells - 1; i >= std::max(0, nmid - overlap); --i) run_cell2d(i, a1g, a2g, 1); }
  } else if (baxis) {
    // pass A: COLD (phi aligned -> high B), DESCEND b from b_hi to just below the middle (seed frozen end cold)
    hmc.U.cold(); hmc.phi.cold(1.0); if (frozen) hmc.normalize_phi();
    { Real a2g = a2_cold; for (int i = ncells - 1; i >= std::max(0, nmid - overlap); --i) run_cellB(i, a2g, 0); }
    // pass B: disordered-MATTER (phi gaussian -> low B), ASCEND b; gauge cold (equilibrates at beta_phys)
    hmc.U.cold(); hmc.phi.gaussian(hmc.rng, 12345, rep->real, 0.3); if (frozen) hmc.normalize_phi();
    { Real a2g = a2_hot; for (int i = 0; i <= std::min(ncells - 1, nmid + overlap); ++i) run_cellB(i, a2g, 1); }
  } else {
    // pass A: ascend e from e_lo to just past the middle (default COLD/ordered; SWAPSEED: hot)
    if (!swapseed) { hmc.U.cold(); hmc.phi.cold(1.0); }
    else           { hmc.U.hot(hmc.rng, 0.8); hmc.phi.gaussian(hmc.rng, 12345, rep->real, 0.3); }
    if (frozen) hmc.normalize_phi();
    { Real a1g = a1_cold; for (int i = 0; i <= std::min(ncells - 1, nmid + overlap); ++i) run_cell(i, a1g, 0); }
    // pass B: descend e from e_hi to just past the middle (default HOT/disordered; SWAPSEED: cold)
    if (!swapseed) { hmc.U.hot(hmc.rng, 0.8); hmc.phi.gaussian(hmc.rng, 12345, rep->real, 0.3); }
    else           { hmc.U.cold(); hmc.phi.cold(1.0); }
    if (frozen) hmc.normalize_phi();
    { Real a1g = a1_hot; for (int i = ncells - 1; i >= std::max(0, nmid - overlap); --i) run_cell(i, a1g, 1); }
  }

  std::printf("# total_trajectories=%ld  (adaptiveK=%d)\n", llr.traj_tot, adaptiveK ? 1 : 0);
  if (llr.n_slab) std::printf("# SLAB-FLIP mean acceptance = %.4f  (%ld attempts) -- can a collective move cross the barrier?\n",
                              llr.slab_acc_n ? llr.slab_acc_sum / llr.slab_acc_n : 0.0, llr.slab_acc_n);
  // Redundant SORTED footer (human-readable; post-processor de-dups vs the streamed rows by round(e,5)).
  std::printf("# --- sorted footer (rows above are the per-cell streamed copy) ---\n");
  std::sort(rows.begin(), rows.end(), [](const Row& a, const Row& b) { return a.e0 < b.e0; });
  for (const Row& r : rows) emit(r);
  return 0;
}
