// =====================================================================================
// Multicanonical-in-matter driver for SU(2) gauge + FROZEN spin-3 Higgs (binary-tetrahedral).
// Builds a Wang-Landau bias g(B) on the matter hopping B = matter_B(phi,U,rep) so the chain
// TUNNELS the JOINT gauge+matter first-order confined<->Higgs jump (plain HMC + 1D-gauge-LLR cannot,
// because the matter co-jumps). Then reweights to the canonical B density of states -> beta_c.
//
// Per outer iteration: broad_metro_sweep (tunnel B) + HMC trajectory (gauge+matter, biased) +
// optional GH_GUPD gauge sweeps; WL-record the post-iteration B during the build phase.
//
// modes:
//   check  <rep> <L> <beta> <kappa> <mu2> <coups> <Bmin> <Bmax> <nbin> [niter ntherm seed]
//          -> validate the broad move: tracked B_run must equal matter_B to ~1e-6; report tunneling + acc.
//   build  <rep> <L> <beta> <kappa> <mu2> <coups> <Bmin> <Bmax> <nbin> [maxsweep ntherm seed outbase]
//          -> WL g(B) (writes <out>.g), then production reweighted B-histogram (<out>.hist) for Maxwell beta_c.
// env: GH_GUPD="4,1,2[,w,h]" (gauge sweeps, recommended); GH_MUCA_WARM=<file.g> warm-start the bias.
// =====================================================================================
#include "hmc/gauge_higgs_hmc.hpp"
#include "hmc/gauge_link_updater.hpp"
#include "action/scalar_invariants.hpp"
#include "measure/observables.hpp"
#include "rep/rep_general.hpp"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <string>
#include <sstream>
#include <vector>
#include <memory>
#include <algorithm>

using namespace gh;
static_assert(kN == 2, "su2_mucab is the SU(2) muca driver: build with NCOL=2");

static std::unique_ptr<Representation<kN>> make_rep(std::string spec) {
  bool real = false;
  const auto colon = spec.find(':');
  if (colon != std::string::npos) { real = (spec.substr(colon + 1) == "real"); spec = spec.substr(0, colon); }
  std::vector<int> rows; std::stringstream ss(spec); std::string t;
  while (std::getline(ss, t, ',')) if (!t.empty()) rows.push_back(std::atoi(t.c_str()));
  if (rows.empty()) throw std::runtime_error("bad rep spec '" + spec + "'");
  return std::make_unique<GeneralRep<kN>>(rows, real ? GeneralRep<kN>::RealType::Real : GeneralRep<kN>::RealType::Complex);
}

int main(int argc, char** argv) {
  std::setvbuf(stdout, nullptr, _IOLBF, 0);
  if (argc < 11) {
    std::fprintf(stderr, "usage: %s <check|build> <rep> <L> <beta> <kappa> <mu2> <coups> <Bmin> <Bmax> <nbin>"
                         " [maxsweep ntherm seed outbase]\n", argv[0]);
    return 1;
  }
  const std::string mode = argv[1];
  std::unique_ptr<Representation<kN>> rep;
  try { rep = make_rep(argv[2]); }
  catch (const std::exception& e) { std::fprintf(stderr, "rep error: %s\n", e.what()); return 1; }
  CasimirChannels<kN> ch(*rep);

  auto af = [&](int i, double d){ return i < argc ? std::atof(argv[i]) : d; };
  auto ai = [&](int i, long d){ return i < argc ? std::atol(argv[i]) : d; };
  const int    L     = (int)ai(3, 4);
  const double beta  = af(4, 2.05), kappa = af(5, 4.5), mu2 = af(6, 0.113);
  std::vector<Real> f; { std::stringstream ss(argv[7]); std::string t; while (std::getline(ss, t, ',')) if (!t.empty()) f.push_back(std::atof(t.c_str())); }
  if ((int)f.size() != ch.n_channels()) { std::fprintf(stderr, "need %d couplings, got %zu\n", ch.n_channels(), f.size()); return 1; }
  const double Bmin = af(8, 900), Bmax = af(9, 1700); const int nbin = (int)ai(10, 80);
  const long   maxsweep = ai(11, 200000);
  const int    ntherm = (int)ai(12, 300);
  const std::uint64_t seed = (std::uint64_t)ai(13, 7);
  const char*  outbase = argc > 14 ? argv[14] : "su2muca";

  MultiInvariantPotential<kN> pot(ch, f, mu2);
  std::array<int, kDim> ext{}; for (int m = 0; m < kDim; ++m) ext[m] = L;
  GaugeHiggsHMC<kDim, kN> hmc(ext, *rep, seed);
  hmc.beta = beta; hmc.kappa = kappa; hmc.tau = 1.0; hmc.nmd = 24; hmc.potential = &pot;   // mu2 is inside pot
  hmc.frozen_phi = true;
  // hot start (lands in one phase); normalize to |phi|=1
  hmc.U.hot(hmc.rng, 0.8); hmc.phi.gaussian(hmc.rng, 12345, rep->real, 0.3); hmc.normalize_phi();
  const GaugeUpdaterCfg gupd = GaugeUpdaterCfg::from_env(std::getenv("GH_GUPD"));
  const Real w = std::getenv("GH_MUCA_W") ? std::atof(std::getenv("GH_MUCA_W")) : 0.4;   // broad-move width (tune for ~0.3-0.5 acc)
  for (int t = 0; t < ntherm; ++t) { hmc.trajectory(); if (gupd.enabled) run_gauge_update<kDim, kN>(hmc, gupd, hmc.traj_count); }

  u1::MucaB W(Bmin, Bmax, nbin);
  if (const char* wf = std::getenv("GH_MUCA_WARM")) { if (W.load(wf)) std::printf("# warm-started bias from %s (f=%.4f)\n", wf, W.f); }
  hmc.mucab = &W;
  // Flatness band: require histogram flatness ONLY over the reachable basin region, NOT the full window.
  // The window [Bmin,Bmax] is kept wide so production records the full P(B) for reweighting, but the two
  // physical basins (confined/Higgs) occupy only the centre -- the extreme tails are never sampled, so a
  // band touching them pins min(H)=0 and f never halves. Override with GH_MUCA_BAND="lo,hi".
  double band_lo = Bmin + 0.05 * (Bmax - Bmin), band_hi = Bmax - 0.05 * (Bmax - Bmin);
  if (const char* bd = std::getenv("GH_MUCA_BAND")) {
    double lo, hi; if (std::sscanf(bd, "%lf,%lf", &lo, &hi) == 2) { band_lo = lo; band_hi = hi; }
  }
  const double Bmid = 0.5 * (Bmin + Bmax);
  std::printf("# flatness band = [%g,%g]  (window [%g,%g])\n", band_lo, band_hi, Bmin, Bmax);

  std::printf("# su2_mucab %s: rep=%s d=%d L=%d beta=%g kappa=%g mu2=%g B=[%g,%g] nbin=%d GH_GUPD=%s\n",
              mode.c_str(), rep->name().c_str(), rep->d, L, beta, kappa, mu2, Bmin, Bmax, nbin,
              std::getenv("GH_GUPD") ? std::getenv("GH_GUPD") : "(none)");

  // ---------------- CHECK mode: validate the broad move + tunneling ----------------
  if (mode == "check") {
    const int niter = (int)ai(11, 200);
    double Bvis_lo = 1e18, Bvis_hi = -1e18, maxtrack = 0;
    for (int it = 0; it < niter; ++it) {
      const double accm = hmc.broad_metro_sweep(Rng::key(0xABCD, (std::uint64_t)it), w);
      const double track_err = std::fabs(hmc.B_run - double(hmc.matter_B_now()));   // FD/consistency gate
      maxtrack = std::max(maxtrack, track_err);
      hmc.trajectory();
      if (gupd.enabled) run_gauge_update<kDim, kN>(hmc, gupd, hmc.traj_count);
      const double B = double(hmc.matter_B_now());
      Bvis_lo = std::min(Bvis_lo, B); Bvis_hi = std::max(Bvis_hi, B);
      if (it % 20 == 0) std::printf("# it %d  broad_acc=%.2f  B=%.1f  |B_run-B|=%.2e  L_link=%.4f\n",
                                    it, accm, B, track_err, B / (2.0 * L * L * L * L * kDim));
    }
    std::printf("# CHECK done: max |B_run - matter_B| = %.3e (must be < ~1e-4); B visited [%.0f,%.0f] (mid=%.0f)\n",
                maxtrack, Bvis_lo, Bvis_hi, Bmid);
    std::printf("# tracking %s ; tunneling-span %s\n", maxtrack < 1e-3 ? "OK" : "FAIL(dB bug!)",
                (Bvis_lo < Bmid && Bvis_hi > Bmid) ? "crosses mid" : "ONE BASIN (widen/tune)");
    return 0;
  }

  // ---------------- BUILD mode: Wang-Landau g(B), then production reweight ----------------
  // flat_target: min/mean flatness that triggers an f-halving. The default 0.8 is TOO STRICT for a
  // first-order barrier (the barrier-top bins are transit-only -> few counts -> min/mean plateaus ~0.65
  // at f=1 and never crosses 0.8 -> f never halves -> coarse g). Lower it (GH_MUCA_FLAT~0.6-0.7) so f
  // shrinks; a smaller f gives a FLATTER g and hence FASTER round-trips. Also: g is saved every outer
  // iteration (not only on halving) so a frozen bias can be grabbed / warm-restarted at any time, and a
  // round-trip counter (full confined<->Higgs crossings) is reported as the real convergence signal.
  const double flat_target = std::getenv("GH_MUCA_FLAT") ? std::atof(std::getenv("GH_MUCA_FLAT")) : 0.8;
  // GH_MUCA_NB = broad sphere-Metropolis sweeps per outer step (default 1). The broad move is the only
  // efficient B-mover; the HMC trajectory barely shifts B. Doing several (cheap, matter-only) broad sweeps
  // per trajectory speeds B-diffusion -> faster round-trips -> faster WL convergence AND, critically, a
  // FROZEN g that actually round-trips in production (a single-halving f=0.5 g traps the chain in one basin).
  const int nb = std::getenv("GH_MUCA_NB") ? std::max(1, std::atoi(std::getenv("GH_MUCA_NB"))) : 1;
  std::printf("# WL build (flatness target %.2f, broad-sweeps/step=%d, halve f, stop f<=0.01):\n", flat_target, nb);
  char gpath[512]; std::snprintf(gpath, sizeof gpath, "%s.g", outbase);
  long sweep = 0; int stage = 0; double Bvis_lo = 1e18, Bvis_hi = -1e18; bool tunneled = false;
  long rtrips = 0; int basin = 0;   // basin: -1 confined, +1 Higgs, 0 unknown; rtrips = full round trips
  const double bLo = Bmid - 0.1 * (Bmax - Bmin), bHi = Bmid + 0.1 * (Bmax - Bmin);
  while (sweep < maxsweep && W.f > 0.01) {
    for (int k = 0; k < 2000 && sweep < maxsweep; ++k, ++sweep) {
      for (int ib = 0; ib < nb; ++ib)
        hmc.broad_metro_sweep(Rng::key(0xABCE, (std::uint64_t)sweep, (std::uint64_t)ib), w);
      hmc.trajectory();
      if (gupd.enabled) run_gauge_update<kDim, kN>(hmc, gupd, hmc.traj_count);
      const double B = double(hmc.matter_B_now());
      W.wl_record(B);
      Bvis_lo = std::min(Bvis_lo, B); Bvis_hi = std::max(Bvis_hi, B);
      if (B < bLo) { if (basin == 1) ++rtrips; basin = -1; }       // count a round trip per Higgs->confined return
      else if (B > bHi) basin = 1;
      if (B < Bmid - 0.1 * (Bmax - Bmin)) tunneled |= (Bvis_hi > Bmid + 0.1 * (Bmax - Bmin));
      if (sweep % 250 == 0) std::printf("#   sweep %ld f=%.4f B=%.0f visited[%.0f,%.0f] L_link=%.4f flat=%.2f rt=%ld tun=%d\n",
          sweep, W.f, B, Bvis_lo, Bvis_hi, B / (2.0 * L * L * L * L * kDim), W.flatness(band_lo, band_hi), rtrips, (int)tunneled);
    }
    const double flat = W.flatness(band_lo, band_hi);
    std::printf("# sweep %ld stage %d f=%.4f flatness=%.2f  B[%.0f,%.0f] rt=%ld tunneled=%d\n",
                sweep, stage, W.f, flat, Bvis_lo, Bvis_hi, rtrips, (int)tunneled);
    W.save(gpath);   // periodic save: frozen bias always available for warm-restart / produce-only
    if (flat > flat_target) { W.halve_f(); ++stage; W.save(gpath); }
  }
  W.save(gpath);
  std::printf("# DONE build f=%.4f B[%.0f,%.0f] mid=%.0f rt=%ld tunneled=%s\n", W.f, Bvis_lo, Bvis_hi, Bmid, rtrips, tunneled ? "YES" : "NO");

  // production: FROZEN bias. Record (A,B) per config so we can REWEIGHT OFFLINE in BOTH directions:
  //   biased sample ~ exp(-(beta*A - kappa*B + V) - g(B)).  Canonical at (beta',kappa') weight:
  //     w = exp( -(beta'-beta)*A + (kappa'-kappa)*B + g(B) ).   [+g(B) undoes the exp(-S-g) bias]
  //   => beta_c(kappa=4.5): scan beta' at kappa'=kappa, equal-weight bimodal P(B). (needs A -- recorded here)
  //   => kappa_c(beta):     scan kappa' at beta'=beta, equal-weight. (TRIVIAL: needs only B -- this is the
  //      natural muca-in-B reweight, exactly the asymmetry the build-beta question exposed.)
  // A = gauge action at beta=1 (= dS_gauge/dbeta), the quantity beta multiplies.
  W.reset_hist();
  std::vector<double> Hw(nbin, 0.0);
  char abp[512]; std::snprintf(abp, sizeof abp, "%s.ab", outbase);
  FILE* abf = std::fopen(abp, "w");
  std::fprintf(abf, "# A(gauge action @beta=1)  B(matter hopping)  g(B)   [build beta=%g kappa=%g L=%d nbonds=%d]\n",
               beta, kappa, L, (int)(L*L*L*L*kDim));
  const long nprod = 40000;
  int rt = 0; bool inHi = false;
  for (long t = 0; t < nprod; ++t) {
    for (int ib = 0; ib < nb; ++ib)
      hmc.broad_metro_sweep(Rng::key(0xABCF, (std::uint64_t)t, (std::uint64_t)ib), w);
    hmc.trajectory();
    if (gupd.enabled) run_gauge_update<kDim, kN>(hmc, gupd, hmc.traj_count);
    const double B = double(hmc.matter_B_now());
    const double A = double(gauge_action<kDim, kN>(hmc.U, 1.0));   // for the beta-reweight
    Hw[W.bin(B)] += std::exp(W.gval(B));   // undo bias exp(-S-g): canonical density = biased-visit * exp(+g)
    std::fprintf(abf, "%.7g %.7g %.7g\n", A, B, W.gval(B));
    if (!inHi && B > Bmid + 0.1 * (Bmax - Bmin)) { inHi = true; ++rt; }
    if (inHi && B < Bmid - 0.1 * (Bmax - Bmin)) { inHi = false; ++rt; }
    if (t % 2000 == 0) std::printf("#   prod %ld B=%.0f A=%.1f round-trips=%d\n", t, B, A, rt / 2);
  }
  std::fclose(abf);
  char hp[512]; std::snprintf(hp, sizeof hp, "%s.hist", outbase);
  FILE* fp = std::fopen(hp, "w");
  std::fprintf(fp, "# B  reweighted_density  g(B)   (beta=%g kappa=%g L=%d nbonds=%d)\n", beta, kappa, L, (int)(L*L*L*L*kDim));
  for (int i = 0; i < nbin; ++i) std::fprintf(fp, "%g %g %g\n", Bmin + (i + 0.5) * W.dB, Hw[i], W.g[i]);
  std::fclose(fp);
  std::printf("# production round-trips=%d ; wrote %s (g) %s (P(B)) %s (A,B series for offline reweight)\n",
              rt / 2, gpath, hp, abp);
  return 0;
}
