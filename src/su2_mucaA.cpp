// =====================================================================================
// Multicanonical-in-GAUGE-ACTION driver for SU(2) gauge + FROZEN spin-3 Higgs (-> 2T).
// A-AXIS analog of src/su2_mucab.cpp (which biases the MATTER hopping B). Builds a Wang-Landau
// bias g(A) on the EXTENSIVE gauge plaquette action  A = gauge_action(U,beta=1) = sum_pl (1-(1/2)ReTrU_pl)
// so the chain TUNNELS the first-order GAUGE-freezing (confined <-> frozen) jump. Plain HMC, the
// two-branch Maxwell, and per-window LLR all fail to cross this barrier; flattening the A-barrier with
// g(A) lets the exact A-biased HMC random-walk A across it, and the frozen Higgs (which CO-JUMPS)
// co-relaxes via the UNBIASED broad matter Metropolis move each outer step. Then reweight the biased
// visits by exp(+g(A)) -> canonical density of states rho(A) at (beta_sim,kappa) -> equal-weight beta_c.
//
// A is conjugate to beta (weight exp(-S), S = beta*A - kappa*B + V). Frozen phase: high plaq -> LOW A
// (~1170 @ L=6). Confined phase: low plaq -> HIGH A (~6000 @ L=6). The barrier sits between.
//
// MECHANISM (mirror of su2_mucab, axes swapped) -- three EXACT kernels, each leaving exp(-S - g(A)) invariant:
//   1. muca_gauge_sweep : the STRONG A-mover -- a muca-aware SU(2) HEATBATH at beta_eff=beta+g'(A) (proposes
//      strongly ORDERED links in the over-filled basin; exact Metropolis-Hastings accept) that ORDERS the gauge
//      across the first-order interface, plus cheap center-flips (dS_H==0) and optional metro. A_run tracked
//      incrementally with the exact g(A_run+dA)-g(A_run) correction. See the function header for the derivation.
//   2. A-biased HMC     : the gauge force uses beta_eff = beta + g'(A) and the accept ADDS dg=g(A_f)-g(A_i)
//      (GaugeHiggsHMC::mucaA hook, gated -> null == byte-identical); supplies the matter MD dynamics.
//   3. broad matter move: UNBIASED (mucab == null; leaves A unchanged) so the Higgs CO-relaxes at each A (the
//      matter co-jumps at this transition, so it must equilibrate as A moves; kernel-3 + kernel-2 do that).
// All three are exact, so the SAME chain runs in build and production and the reweight recovers rho(A) with NO
// systematic bias. (GH_GUPD, if set, only helps the unbiased thermalization settle into one basin first.)
//
// modes:
//   check  <rep> <L> <beta> <kappa> <mu2> <coups> <Amin> <Amax> <nbin> [niter ntherm seed]
//          -> validate the A move: tracked A must equal gauge_A_now to ~1e-6; report tunneling span + acc.
//   build  <rep> <L> <beta> <kappa> <mu2> <coups> <Amin> <Amax> <nbin> [maxsweep ntherm seed outbase]
//          -> WL g(A) (writes <out>.gA), then FROZEN-bias production reweighted histogram (<out>.histA)
//             + round-trip count for the equal-weight beta_c (scripts/su2_mucaA_betac.py).
// env: GH_MUCAA_GS="n_hb,n_center,n_metro,width,hits" (gauge sweep; default 2,1,0,0.3,4 -- n_hb is the key knob);
//      GH_MUCAA_F0=<f0> (initial WL increment, large=fast spread; default 1); GH_MUCAA_HMC_EVERY=<N> (HMC every
//      N steps, 0=off; default 1); GH_MUCA_WARM=<file.gA> warm-start; GH_MUCA_FLAT (flatness target, default 0.8);
//      GH_MUCA_NB (broad matter sweeps/step, default 1); GH_MUCA_W (broad-move width, default 0.03);
//      GH_MUCA_BAND="lo,hi" (flatness band); GH_MUCA_NMD (HMC nmd); GH_MUCA_NPROD (production steps, default 40000);
//      GH_GUPD (thermalization-only gauge mixing).
// =====================================================================================
#include "hmc/gauge_higgs_hmc.hpp"
#include "hmc/gauge_link_updater.hpp"
#include "action/scalar_invariants.hpp"
#include "action/vacuum_alignment.hpp"   // singlet_vev (2T-singlet VEV for the coset jump)
#include "rep/finite_subgroups.hpp"      // close_group, gens_2T (build the 24-element 2T group)
#include "measure/observables.hpp"
#include "measure/unitary_gauge_link.hpp"  // measure_reduced_2T (P_2T phase separator for the equal-weight)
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
static_assert(kN == 2, "su2_mucaA is the SU(2) muca-in-A driver: build with NCOL=2");

static std::unique_ptr<Representation<kN>> make_rep(std::string spec) {
  bool real = false;
  const auto colon = spec.find(':');
  if (colon != std::string::npos) { real = (spec.substr(colon + 1) == "real"); spec = spec.substr(0, colon); }
  std::vector<int> rows; std::stringstream ss(spec); std::string t;
  while (std::getline(ss, t, ',')) if (!t.empty()) rows.push_back(std::atoi(t.c_str()));
  if (rows.empty()) throw std::runtime_error("bad rep spec '" + spec + "'");
  return std::make_unique<GeneralRep<kN>>(rows, real ? GeneralRep<kN>::RealType::Real : GeneralRep<kN>::RealType::Complex);
}

// ============================ EXACT muca-in-A gauge sweep (the strong A-mover) ============================
// The A-biased HMC alone barely shifts A (~20/traj), and center-flip+metro CANNOT ORDER the SU(2) gauge to
// climb from the confined (low-plaq) to the frozen (high-plaq) basin -- the classic critical slowing at a
// first-order interface. The efficient ordering mover is the SU(2) gauge HEATBATH, made muca-aware:
//   (H) HEATBATH-at-beta_eff (Kennedy-Pendleton): propose U' from the EXACT Wilson conditional at an ELEVATED
//       beta_eff = beta + g'(A_run) (the bias slope; large in the over-filled basin -> strongly ordered draws
//       that cross the barrier). Metropolis-HASTINGS accept corrects the beta_eff proposal EXACTLY:
//         a = min(1, exp( (beta_eff-beta)*dA - dS_h - dg )),  dg = g(A_run+dA)-g(A_run), dS_h at PHYSICAL kappa.
//       (Proposal ratio q(U|U')/q(U'|U)=exp(beta_eff*dA) cancels the physical-beta Wilson factor to leave this;
//       valid for ANY beta_eff since the staple V is fixed for the single-link move -> detailed balance exact.)
//   (A) CENTER FLIP  U -> -U: dS_H==0 (center-blind spin-3 rep) -> cheap Z2-sector A moves; accept on beta*dA+dg.
//   (C) MULTI-HIT METRO  U'=exp(i w xi)U: fine local A moves; accept on beta*dA + dS_h + dg.
// Every move accepts on the EXACT biased weight, A_run tracked incrementally, so the kernel leaves
// exp(-S - g(A)) invariant (S = beta*A - kappa*B + V) and runs in PRODUCTION too. phi is FIXED during the
// sweep (valid gauge-conditional sub-kernel). RNG keys (0xCA*/0xCB*) are disjoint from HMC/broad-move keys.
static double muca_gauge_sweep(GaugeHiggsHMC<kDim, kN>& h, u1::MucaB& W, double& A_run,
                               int n_hb, int n_center, int n_metro, Real mwidth, int mhits,
                               std::uint64_t sweepid) {
  long acc = 0, tot = 0;
  const Real invN = 1.0 / kN;
  // (H) muca-aware heatbath at beta_eff = beta + g'(A_run) -- the ordering barrier-crosser.
  for (int hs = 0; hs < n_hb; ++hs)
    for (std::int64_t s = 0; s < h.lat.vol; ++s)
      for (int mu = 0; mu < kDim; ++mu) {
        const Cmat<kN> V = staple<kDim, kN>(h.U, s, mu);
        const Real beta_eff = h.beta + Real(W.gprime(A_run));       // elevated by the WL bias slope
        const Real k = std::sqrt(std::max(std::abs(det(V)), 1e-300));
        Cmat<kN> Wm = V; Wm *= Complex(1.0 / k, 0.0);               // W = V/|..| in SU(2)
        const Real alpha = 2.0 * (beta_eff * invN) * k;             // heatbath concentration at beta_eff
        const Cmat<kN> X = su2_heatbath_draw(alpha, h.rng, Rng::key(0xCB31, sweepid, s, mu,
                                                                    static_cast<std::uint64_t>(hs)));
        Cmat<kN> Up = X * Wm.dagger(); reunitarize<kN>(Up);          // exact Wilson-conditional draw @ beta_eff
        const Cmat<kN> Uo = h.U(s, mu);
        Cmat<kN> dU = Up; dU -= Uo;
        const Real dA = -invN * reTrProd(dU, V);
        const std::int64_t y = h.lat.neighbor_fwd(s, mu);
        const DVec px = h.phi.get(s), py = h.phi.get(y);
        const Real dSh = -2.0 * h.kappa * (dot(px, h.rep->rotate(Up, py)).real()
                                         - dot(px, h.rep->rotate(Uo, py)).real());
        const double dg = W.gval(A_run + dA) - W.gval(A_run);
        // MH accept: exp((beta_eff-beta)*dA - dSh - dg)  =>  dS = -(beta_eff-beta)*dA + dSh + dg.
        const Real dS = -(beta_eff - h.beta) * dA + dSh + Real(dg);
        const double r = h.rng.uniform(Rng::key(0xCB32, sweepid, s, mu, static_cast<std::uint64_t>(hs)));
        const bool inwin = (A_run + dA >= W.Bmin && A_run + dA <= W.Bmax);   // HARD window wall (g=+inf outside)
        if (inwin && (dS <= 0.0 || r < std::exp(-dS))) { h.U(s, mu) = Up; A_run += dA; ++acc; }
        ++tot;
      }
  // (A) center flips: cheap Z2 A-moves (dS_H == 0, center-blind).
  for (int cs = 0; cs < n_center; ++cs)
    for (std::int64_t s = 0; s < h.lat.vol; ++s)
      for (int mu = 0; mu < kDim; ++mu) {
        const Cmat<kN> Uo = h.U(s, mu);
        Cmat<kN> Up = Uo; Up *= Complex(-1.0, 0.0);                 // z = -I
        const Cmat<kN> Sig = staple<kDim, kN>(h.U, s, mu);
        Cmat<kN> dU = Up; dU -= Uo;
        const Real dA = -invN * reTrProd(dU, Sig);
        const double dg = W.gval(A_run + dA) - W.gval(A_run);
        const Real dS = h.beta * dA + Real(dg);
        const double r = h.rng.uniform(Rng::key(0xCA71, sweepid, s, mu, static_cast<std::uint64_t>(cs)));
        const bool inwin = (A_run + dA >= W.Bmin && A_run + dA <= W.Bmax);   // HARD window wall (g=+inf outside)
        if (inwin && (dS <= 0.0 || r < std::exp(-dS))) { h.U(s, mu) = Up; A_run += dA; ++acc; }
        ++tot;
      }
  // (C) multi-hit metro: fine A moves.
  for (int ms = 0; ms < n_metro; ++ms)
    for (std::int64_t s = 0; s < h.lat.vol; ++s)
      for (int mu = 0; mu < kDim; ++mu) {
        const Cmat<kN> Sig = staple<kDim, kN>(h.U, s, mu);
        const std::int64_t y = h.lat.neighbor_fwd(s, mu);
        const DVec px = h.phi.get(s), py = h.phi.get(y);
        Cmat<kN> Uo = h.U(s, mu);
        Real h_old = dot(px, h.rep->rotate(Uo, py)).real();
        for (int hh = 0; hh < mhits; ++hh) {
          AlgVec<kN> g{};
          for (int a = 0; a < n_gen<kN>(); ++a)
            g[a] = mwidth * h.rng.gauss(Rng::key(0xCA73, sweepid, s, mu,
                                                 static_cast<std::uint64_t>(a) * 64 + hh + ms * 8));
          const Cmat<kN> Up = expi<kN>(alg_to_mat<kN>(g)) * Uo;
          Cmat<kN> dU = Up; dU -= Uo;
          const Real dA = -invN * reTrProd(dU, Sig);
          const Real h_new = dot(px, h.rep->rotate(Up, py)).real();
          const Real dSh = -2.0 * h.kappa * (h_new - h_old);
          const double dg = W.gval(A_run + dA) - W.gval(A_run);
          const Real dS = h.beta * dA + dSh + Real(dg);
          const double r = h.rng.uniform(Rng::key(0xCA74, sweepid, s, mu,
                                                  static_cast<std::uint64_t>(hh) + ms * 64));
          const bool inwin = (A_run + dA >= W.Bmin && A_run + dA <= W.Bmax);   // HARD window wall (g=+inf outside)
          if (inwin && (dS <= 0.0 || r < std::exp(-dS))) { h.U(s, mu) = Up; Uo = Up; h_old = h_new; A_run += dA; ++acc; }
          ++tot;
        }
      }
  return tot ? double(acc) / double(tot) : 0.0;
}

// ============================ EXACT muca-aware 2T-COSET JUMP (the large-kappa A-crosser) ============================
// The heatbath ORDERS the gauge but is VETOED by the matter at large kappa (dS_h ~ kappa); at kappa=16 the matter
// is highly ordered (L_link~0.91) in BOTH phases and its induced ferromagnetic coupling makes reordering the gauge
// (either way) fight the matter -> heatbath acc ~1% -> the barrier is a co-adaptation wall. The 2T-COSET jump
// sidesteps it: U -> Omega(s)^dag g Omega(s) U with g uniform over the 24 elements of 2T and Omega(s) aligning
// phi_s to the 2T-singlet VEV. In the local matter frame this is h -> g h, so for the 2T-locked Higgs dS_H == 0 BY
// CONSTRUCTION (matter-invariant) -> it moves A paying ONLY the Wilson dS_g + the bias dg, NO matter veto. So it
// disorders/orders the gauge FREELY and CROSSES the barrier. Proposal symmetric (g,g^-1 both in 2T, uniform) ->
// exact Metropolis on the EXACT dS_g + dS_h(kept for the finite align tol) + dg. A_run tracked incrementally.
static double muca_coset_sweep(GaugeHiggsHMC<kDim, kN>& h, u1::MucaB& W, double& A_run,
                               const std::vector<Cmat<kN>>& G2T, const DVec& vev, int n_coset,
                               std::uint64_t sweepid) {
  const int ng = static_cast<int>(G2T.size());
  if (ng == 0 || n_coset <= 0) return -1.0;
  const Real invN = 1.0 / kN;
  std::vector<Cmat<kN>> Om(h.lat.vol);                    // phi FIXED during the sweep -> precompute Omega(s) once
  #pragma omp parallel for schedule(dynamic, 64)
  for (std::int64_t s = 0; s < h.lat.vol; ++s) Om[s] = align_to_vev<kN>(h.phi.get(s), vev, *h.rep);
  long acc = 0, tot = 0;
  for (int cs = 0; cs < n_coset; ++cs)
    for (std::int64_t s = 0; s < h.lat.vol; ++s)
      for (int mu = 0; mu < kDim; ++mu) {
        const Cmat<kN> Uo = h.U(s, mu);
        int gi = static_cast<int>(h.rng.uniform(Rng::key(0xCC01, sweepid, s, mu,
                                                          static_cast<std::uint64_t>(cs))) * ng);
        if (gi >= ng) gi = ng - 1;
        Cmat<kN> Up = Om[s].dagger() * G2T[gi] * Om[s] * Uo; reunitarize<kN>(Up);   // U -> Omega^dag g Omega U
        const Cmat<kN> Sig = staple<kDim, kN>(h.U, s, mu);
        Cmat<kN> dU = Up; dU -= Uo;
        const Real dA = -invN * reTrProd(dU, Sig);
        const std::int64_t y = h.lat.neighbor_fwd(s, mu);
        const DVec px = h.phi.get(s), py = h.phi.get(y);
        const Real dSh = -2.0 * h.kappa * (dot(px, h.rep->rotate(Up, py)).real()   // ~0 by construction (kept exact)
                                         - dot(px, h.rep->rotate(Uo, py)).real());
        const double dg = W.gval(A_run + dA) - W.gval(A_run);
        const Real dS = h.beta * dA + dSh + Real(dg);
        const double r = h.rng.uniform(Rng::key(0xCC02, sweepid, s, mu, static_cast<std::uint64_t>(cs)));
        const bool inwin = (A_run + dA >= W.Bmin && A_run + dA <= W.Bmax);   // HARD window wall (g=+inf outside)
        if (inwin && (dS <= 0.0 || r < std::exp(-dS))) { h.U(s, mu) = Up; A_run += dA; ++acc; }
        ++tot;
      }
  return tot ? double(acc) / double(tot) : 0.0;
}

int main(int argc, char** argv) {
  std::setvbuf(stdout, nullptr, _IOLBF, 0);
  if (argc < 11) {
    std::fprintf(stderr, "usage: %s <check|build> <rep> <L> <beta> <kappa> <mu2> <coups> <Amin> <Amax> <nbin>"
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
  const int    L     = (int)ai(3, 6);
  const double beta  = af(4, 1.85), kappa = af(5, 16.0), mu2 = af(6, 0.113);
  std::vector<Real> f; { std::stringstream ss(argv[7]); std::string t; while (std::getline(ss, t, ',')) if (!t.empty()) f.push_back(std::atof(t.c_str())); }
  if ((int)f.size() != ch.n_channels()) { std::fprintf(stderr, "need %d couplings, got %zu\n", ch.n_channels(), f.size()); return 1; }
  const double Amin = af(8, 600), Amax = af(9, 7000); const int nbin = (int)ai(10, 80);
  const long   maxsweep = ai(11, 200000);
  const int    ntherm = (int)ai(12, 300);
  const std::uint64_t seed = (std::uint64_t)ai(13, 7);
  const char*  outbase = argc > 14 ? argv[14] : "su2mucaA";

  MultiInvariantPotential<kN> pot(ch, f, mu2);
  std::array<int, kDim> ext{}; for (int m = 0; m < kDim; ++m) ext[m] = L;
  GaugeHiggsHMC<kDim, kN> hmc(ext, *rep, seed);
  hmc.beta = beta; hmc.kappa = kappa; hmc.tau = 1.0;
  hmc.nmd = std::getenv("GH_MUCA_NMD") ? std::max(1, std::atoi(std::getenv("GH_MUCA_NMD"))) : 24;
  hmc.potential = &pot;                 // mu2 is inside pot
  hmc.frozen_phi = true;
  // Re-seed the config into a chosen basin: cold=ORDERED (identity links + uniformly-aligned matter -> frozen,
  // low A), hot=DISORDERED (random links + random matter -> confined, high A). Used at init AND, optionally,
  // to FLIP basins mid-build (two-sided WL: fill g from BOTH basins so the empty barrier-top gap becomes an
  // attractive funnel that the chain trickles into from both sides -> the gap fills and the barrier bridges).
  auto seed_basin = [&](bool cold) {
    if (cold) {
      hmc.U.cold();                                 // identity links = fully ordered gauge (low A / high plaq)
      hmc.phi.gaussian(hmc.rng, 12345, rep->real, 0.3); hmc.normalize_phi();
      const DVec v0 = hmc.phi.get(0);               // align every site to site-0's unit vector (ordered matter)
      for (std::int64_t s = 0; s < hmc.lat.vol; ++s) hmc.phi.set(s, v0);
    } else {
      hmc.U.hot(hmc.rng, 0.8); hmc.phi.gaussian(hmc.rng, 12345, rep->real, 0.3); hmc.normalize_phi();
    }
  };
  const bool cold_start = []{ const char* e = std::getenv("GH_COLD"); return e && std::atoi(e) != 0; }();
  seed_basin(cold_start);
  const GaugeUpdaterCfg gupd = GaugeUpdaterCfg::from_env(std::getenv("GH_GUPD"));
  const Real w = std::getenv("GH_MUCA_W") ? std::atof(std::getenv("GH_MUCA_W")) : 0.03;  // broad matter-move width
  // Exact muca-in-A gauge-sweep params GH_MUCAA_GS="n_hb,n_center,n_metro,width,hits,n_coset" (the strong A-mover;
  // runs in BOTH build and production since it is exact). Default: 0 heatbath + 1 center + 0 metro + 4 COSET.
  // The 2T-COSET jump (n_coset) is the KEY mover at large kappa -- matter-invariant, so it crosses the barrier
  // WITHOUT the heatbath's matter veto. n_coset is the barrier-crossing knob; more => larger A-steps => faster
  // round-trips (round-trip time ~ (A-range / A-step)^2 for local moves).
  int gs_hb = 0, gs_nc = 1, gs_nm = 0, gs_hits = 4, gs_ncoset = 4; Real gs_w = 0.3;
  if (const char* e = std::getenv("GH_MUCAA_GS")) {
    double a, b, c, d, ee, ff; int n = std::sscanf(e, "%lf,%lf,%lf,%lf,%lf,%lf", &a, &b, &c, &d, &ee, &ff);
    if (n >= 1) gs_hb = (int)a;
    if (n >= 2) gs_nc = (int)b;
    if (n >= 3) gs_nm = (int)c;
    if (n >= 4) gs_w = d;
    if (n >= 5) gs_hits = (int)ee;
    if (n >= 6) gs_ncoset = (int)ff;
  }
  // The muca gauge sweep + unbiased broad matter move ALREADY form a complete EXACT sampler of exp(-S-g(A))
  // (gauge-conditional + matter-conditional). The A-biased HMC is an OPTIONAL efficiency aid (collective matter
  // MD dynamics) but is the cost bottleneck (nmd stiff at large kappa). GH_MUCAA_HMC_EVERY=N runs it every N
  // outer steps (0 = never; default 1). Correctness is independent of N (HMC is one more exact kernel).
  const int hmc_every = std::getenv("GH_MUCAA_HMC_EVERY") ? std::atoi(std::getenv("GH_MUCAA_HMC_EVERY")) : 1;
  // MATTER thermalization stays at PHYSICAL beta (mucaA still null here) so it settles into ONE basin;
  // optional GH_GUPD helps the gauge equilibrate. The A-bias attaches AFTER this.
  for (int t = 0; t < ntherm; ++t) { hmc.trajectory(); if (gupd.enabled) run_gauge_update<kDim, kN>(hmc, gupd, hmc.traj_count); }

  u1::MucaB WA(Amin, Amax, nbin);
  // GH_MUCAA_F0: initial WL increment. A LARGE f0 (e.g. 8-16) makes the chain flee each bin after a couple of
  // visits, so it spreads BALLISTICALLY across the full A-range in ~nbin steps (reaches BOTH basins fast); the
  // subsequent halvings refine g. This is the key build accelerator -- and harmless, since the production
  // reweight exp(+g(A)) is EXACT for ANY frozen g, no matter how coarse. Default 1 (classic WL).
  if (const char* e = std::getenv("GH_MUCAA_F0")) { WA.f = std::atof(e); }
  if (const char* wf = std::getenv("GH_MUCA_WARM")) { if (WA.load(wf)) std::printf("# warm-started bias from %s (f=%.4f)\n", wf, WA.f); }
  hmc.mucaA = &WA;                      // A-axis bias active; mucab stays null (broad matter move = UNBIASED)
  // Build the 24-element 2T group + its singlet VEV for the matter-invariant coset-jump crosser (needed
  // whenever gs_ncoset>0). |2T|=24; the VEV is the unique 2T-singlet direction of the spin-3 rep.
  std::vector<Cmat<kN>> G2T = close_group<kN>(gens_2T());
  const DVec coset_vev = singlet_vev<kN>(*rep, G2T).vev;
  std::printf("# 2T-coset crosser: |2T|=%zu  |singlet_vev|=%.4f\n", G2T.size(), std::sqrt(coset_vev.norm2()));
  const long nplaq = (long)L * L * L * L * (kDim * (kDim - 1) / 2);   // n_plaq = L^4 * D(D-1)/2
  // Flatness band: require flatness ONLY over the reachable basin region (the two physical basins occupy
  // the middle; the extreme tails are transit-only so a band touching them pins min(H)=0 -> f never halves).
  double band_lo = Amin + 0.05 * (Amax - Amin), band_hi = Amax - 0.05 * (Amax - Amin);
  if (const char* bd = std::getenv("GH_MUCA_BAND")) {
    double lo, hi; if (std::sscanf(bd, "%lf,%lf", &lo, &hi) == 2) { band_lo = lo; band_hi = hi; }
  }
  const double Amid = 0.5 * (Amin + Amax);
  std::printf("# flatness band = [%g,%g]  (window [%g,%g])\n", band_lo, band_hi, Amin, Amax);
  std::printf("# su2_mucaA %s: rep=%s d=%d L=%d beta=%g kappa=%g mu2=%g A=[%g,%g] nbin=%d nplaq=%ld nmd=%d "
              "gs(hb=%d,nc=%d,nm=%d,w=%g,h=%d,coset=%d) GH_GUPD=%s\n",
              mode.c_str(), rep->name().c_str(), rep->d, L, beta, kappa, mu2, Amin, Amax, nbin, nplaq, hmc.nmd,
              gs_hb, gs_nc, gs_nm, gs_w, gs_hits, gs_ncoset, std::getenv("GH_GUPD") ? std::getenv("GH_GUPD") : "(none)");

  // One outer-step gauge move: the EXACT muca-in-A gauge sweep (strong A-mover). Resync A_run from the exact
  // extensive A first (kills incremental drift), sweep, return the accepted A. Used identically in build+prod.
  auto gauge_move = [&](std::uint64_t sid) -> double {
    double A_run = double(hmc.gauge_A_now());
    if (gs_ncoset > 0) muca_coset_sweep(hmc, WA, A_run, G2T, coset_vev, gs_ncoset, sid ^ 0x5A5A);
    muca_gauge_sweep(hmc, WA, A_run, gs_hb, gs_nc, gs_nm, gs_w, gs_hits, sid);
    return A_run;
  };

  // ---------------- CHECK mode: validate the A move + tunneling span ----------------
  if (mode == "check") {
    const int niter = (int)ai(11, 200);
    const int nb = std::getenv("GH_MUCA_NB") ? std::max(1, std::atoi(std::getenv("GH_MUCA_NB"))) : 1;
    double Avis_lo = 1e18, Avis_hi = -1e18, maxtrack = 0, gacc = 0, cacc = 0;
    for (int it = 0; it < niter; ++it) {
      double accm = 0;
      for (int ib = 0; ib < nb; ++ib)
        accm = hmc.broad_metro_sweep(Rng::key(0xACD0, (std::uint64_t)it, (std::uint64_t)ib), w);
      // exact muca-in-A gauge moves with EXACT A_run tracking -> also validates the increment vs direct A.
      double A_run = double(hmc.gauge_A_now());
      if (gs_ncoset > 0) cacc = muca_coset_sweep(hmc, WA, A_run, G2T, coset_vev, gs_ncoset, Rng::key(0xACD2, (std::uint64_t)it));
      gacc = muca_gauge_sweep(hmc, WA, A_run, gs_hb, gs_nc, gs_nm, gs_w, gs_hits, Rng::key(0xACD1, (std::uint64_t)it));
      const double A_direct = double(hmc.gauge_A_now());
      maxtrack = std::max(maxtrack, std::fabs(A_run - A_direct));   // incremental A_run vs recomputed A
      hmc.trajectory();
      const double A = double(hmc.gauge_A_now());
      Avis_lo = std::min(Avis_lo, A); Avis_hi = std::max(Avis_hi, A);
      if (it % 20 == 0) std::printf("# it %d  broad_acc=%.2f  coset_acc=%.2f gs_acc=%.2f  A=%.1f plaq=%.4f  B=%.1f Llink=%.4f  hmc_acc=%.2f  |Arun-A|=%.1e\n",
                                    it, accm, cacc, gacc, A, 1.0 - A / nplaq, double(hmc.matter_B_now()),
                                    double(hmc.matter_B_now()) / (2.0 * hmc.lat.vol * kDim), hmc.acceptance(), std::fabs(A_run - A_direct));
    }
    std::printf("# CHECK done: A visited [%.0f,%.0f] (mid=%.0f); max |A_run(incremental) - A_direct| = %.2e\n",
                Avis_lo, Avis_hi, Amid, maxtrack);
    std::printf("# dA-tracking %s ; tunneling-span %s\n", maxtrack < 1e-2 ? "OK" : "FAIL(dA formula bug!)",
                (Avis_lo < Amid && Avis_hi > Amid) ? "crosses mid" : "ONE BASIN (needs g build to tunnel)");
    return 0;
  }

  // ---------------- BUILD mode: Wang-Landau g(A), then FROZEN-bias production reweight ----------------
  const double flat_target = std::getenv("GH_MUCA_FLAT") ? std::atof(std::getenv("GH_MUCA_FLAT")) : 0.8;
  const int nb = std::getenv("GH_MUCA_NB") ? std::max(1, std::atoi(std::getenv("GH_MUCA_NB"))) : 1;
  // GH_MUCAA_FLIP=N: every N build sweeps, RE-SEED the config into the opposite basin (two-sided WL). Fills g
  // from BOTH basins so the barrier-top gap (never reached from one side) is approached from both -> bridges.
  const int flip_every = std::getenv("GH_MUCAA_FLIP") ? std::atoi(std::getenv("GH_MUCAA_FLIP")) : 0;
  bool cold_now = cold_start;
  std::printf("# WL build (flatness target %.2f, broad-sweeps/step=%d, f0=%.3g, hmc_every=%d, halve f, stop f<=0.01):\n",
              flat_target, nb, WA.f, hmc_every);
  char gpath[512]; std::snprintf(gpath, sizeof gpath, "%s.gA", outbase);
  long sweep = 0; int stage = 0; double Avis_lo = 1e18, Avis_hi = -1e18; bool tunneled = false;
  long rtrips = 0; int basin = 0;   // basin: -1 frozen(low A), +1 confined(high A); rtrips = full round trips
  const double bLo = Amid - 0.1 * (Amax - Amin), bHi = Amid + 0.1 * (Amax - Amin);

  // ---- per-sample (A, reduced-2T order params, g@sample) dump for a P_2T-CLASSIFIED equal-weight beta_c ----
  // A does NOT separate the two phases at large kappa (confined A-density rises monotonically into the deep-
  // disordered tail -> no confined WELL in A), so equal-weight-in-A has nothing to latch onto, AND a frozen-g
  // production stays TRAPPED in the frozen basin (an imperfect g leaves a residual barrier; only the EVOLVING
  // WL bias actively tunnels). So we record during the WL BUILD (which tunnels, rt>>1), gated to SMALL f where
  // the instantaneous bias is ~adiabatic. |P_2T| separates cleanly (~0.5 frozen vs ~0.1 confined). Each sample
  // carries the (per-sample) canonical weight  w_i(beta) = exp( g_i(A_i) - (beta-beta_sim)*A_i ). The
  // post-processor classifies by P_2T and finds beta with equal cluster weight; an f-extrapolation of beta_c
  // (samples partitioned by their f-stage) checks the residual O(f) bias -> 0. g_i is recorded AT SAMPLE TIME.
  FILE* p2tfp = nullptr;
  const double p2t_fmax = std::getenv("GH_MUCAA_P2T_FMAX") ? std::atof(std::getenv("GH_MUCAA_P2T_FMAX")) : 1.0;
  const int p2t_every = std::getenv("GH_MUCAA_P2T_EVERY") ? std::max(1, std::atoi(std::getenv("GH_MUCAA_P2T_EVERY"))) : 1;
  long p2t_ctr = 0;   // subsample counter (consecutive samples are correlated; measure_reduced_2T is not free)
  if (std::getenv("GH_MUCAA_P2T")) {
    char p2p[512]; std::snprintf(p2p, sizeof p2p, "%s.p2t", outbase);
    p2tfp = std::fopen(p2p, "w");
    if (p2tfp) std::fprintf(p2tfp, "# A plaq2T absP2T fullplaq gA f phase  (beta_sim=%g kappa=%g L=%d nplaq=%ld) phase:0=build 1=prod\n",
                            beta, kappa, L, nplaq);
  }
  auto record_sample = [&](double A, int phase) {
    if (!p2tfp) return;
    if ((p2t_ctr++ % p2t_every) != 0) return;   // subsample (correlated consecutive samples)
    Real plaq2T = 0, poly2T = 0;
    measure_reduced_2T<kDim, kN>(hmc.U, hmc.phi, coset_vev, *rep, G2T, plaq2T, poly2T);
    std::fprintf(p2tfp, "%.1f %.6f %.6f %.6f %.6f %.5f %d\n", A, plaq2T, std::fabs(poly2T),
                 1.0 - A / nplaq, WA.gval(A), WA.f, phase);
  };

  while (sweep < maxsweep && WA.f > 0.01) {
    for (int k = 0; k < 2000 && sweep < maxsweep; ++k, ++sweep) {
      if (flip_every > 0 && sweep > 0 && sweep % flip_every == 0) {   // two-sided WL: re-seed the opposite basin
        cold_now = !cold_now; seed_basin(cold_now);
      }
      for (int ib = 0; ib < nb; ++ib)
        hmc.broad_metro_sweep(Rng::key(0xACE0, (std::uint64_t)sweep, (std::uint64_t)ib), w);
      gauge_move(Rng::key(0xACE1, (std::uint64_t)sweep));   // exact strong A-mover (center flips + metro)
      if (hmc_every > 0 && sweep % hmc_every == 0) hmc.trajectory();   // A-biased HMC (optional matter dynamics)
      const double A = double(hmc.gauge_A_now());
      if (p2tfp && WA.f <= p2t_fmax) record_sample(A, 0);   // record @ sample time, BEFORE this sweep's wl_record
      WA.wl_record(A);
      Avis_lo = std::min(Avis_lo, A); Avis_hi = std::max(Avis_hi, A);
      if (A < bLo) { if (basin == 1) ++rtrips; basin = -1; }   // count a round trip per confined->frozen return
      else if (A > bHi) basin = 1;
      if (A < bLo) tunneled |= (Avis_hi > bHi);
      if (sweep % 250 == 0) std::printf("#   sweep %ld f=%.4f A=%.0f plaq=%.3f visited[%.0f,%.0f] flat=%.2f rt=%ld tun=%d\n",
          sweep, WA.f, A, 1.0 - A / nplaq, Avis_lo, Avis_hi, WA.flatness(band_lo, band_hi), rtrips, (int)tunneled);
    }
    const double flat = WA.flatness(band_lo, band_hi);
    std::printf("# sweep %ld stage %d f=%.4f flatness=%.2f  A[%.0f,%.0f] rt=%ld tunneled=%d\n",
                sweep, stage, WA.f, flat, Avis_lo, Avis_hi, rtrips, (int)tunneled);
    WA.save(gpath);   // periodic save: frozen bias always available for warm-restart / produce-only
    if (flat > flat_target) { WA.halve_f(); ++stage; WA.save(gpath); }
  }
  WA.save(gpath);
  std::printf("# DONE build f=%.4f A[%.0f,%.0f] mid=%.0f rt=%ld tunneled=%s\n",
              WA.f, Avis_lo, Avis_hi, Amid, rtrips, tunneled ? "YES" : "NO");

  // ---- production: FROZEN bias, EXACT chain (muca-in-A gauge sweep + A-biased HMC + unbiased broad matter) ----
  // Every kernel leaves exp(-S - g(A)) invariant EXACTLY, so the reweight below is unbiased regardless of how
  // well g converged. Each visit deposits exp(+g(A)) into its A-bin, undoing the exp(-g) bias so the bin sum is canonical
  // rho(A) at (beta_sim,kappa). Round-trips in the frozen-bias chain = the real tunneling verdict.
  WA.reset_hist();
  std::vector<double> Hw(nbin, 0.0);       // reweighted canonical density (offset-normalized, see below)
  std::vector<long>   Hvis(nbin, 0);       // RAW biased visit histogram (for the log-space reweight in post)
  // The reweight rho_can(A) ~ H_vis(A) * exp(+g(A)) is EXACT for ANY g, but exp(g) OVERFLOWS (g ~ 1e3 here).
  // Subtract g_max so the exponent is <= 0: Hw[i] += exp(g[i]-g_max) = H_vis[i]*exp(g[i]-g_max) ~ rho_can[i]
  // up to the constant exp(-g_max) (cancels in every ratio: equal-weight beta_c, Lee-Kosterlitz, ...). We also
  // dump the RAW H_vis + g so the post-processor can recompute rho in log-space (log rho = log H_vis + g).
  const double g_max = *std::max_element(WA.g.begin(), WA.g.end());
  const long nprod = std::getenv("GH_MUCA_NPROD") ? std::atol(std::getenv("GH_MUCA_NPROD")) : 40000;
  int pbasin = 0; long pcross = 0;
  double pAlo = 1e18, pAhi = -1e18;
  // Production also records (phase=1): a FROZEN-g chain, so its samples are the gold-standard exact reweight
  // IF it tunnels. (At an imperfectly-converged g it may stay trapped in one basin -> then the build samples,
  // phase=0, carry the verdict.) Same p2tfp/record_sample opened above the build loop.
  for (long t = 0; t < nprod; ++t) {
    for (int ib = 0; ib < nb; ++ib)
      hmc.broad_metro_sweep(Rng::key(0xACF0, (std::uint64_t)t, (std::uint64_t)ib), w);
    gauge_move(Rng::key(0xACF1, (std::uint64_t)t));   // EXACT muca-in-A gauge sweep (strong A-mover; exact => in prod)
    if (hmc_every > 0 && t % hmc_every == 0) hmc.trajectory();   // EXACT A-biased HMC (optional matter dynamics)
    const double A = double(hmc.gauge_A_now());
    const int bi = WA.bin(A);
    Hw[bi] += std::exp(WA.g[bi] - g_max);   // canonical density (offset-normalized) = biased-visit * exp(+g)
    Hvis[bi] += 1;                          // raw biased histogram (robust log-space reweight in post-processor)
    record_sample(A, 1);                    // per-sample reduced-2T order params + frozen g(A) for the P_2T reweight
    pAlo = std::min(pAlo, A); pAhi = std::max(pAhi, A);
    const int b = (A < bLo) ? -1 : (A > bHi) ? +1 : 0;
    if (b != 0) { if (pbasin != 0 && b != pbasin) ++pcross; pbasin = b; }
    if (t % 2000 == 0) std::printf("#   prod %ld A=%.0f plaq=%.3f round-trips=%ld\n", t, A, 1.0 - A / nplaq, pcross / 2);
  }
  if (p2tfp) { std::fclose(p2tfp); std::printf("# wrote %s.p2t (per-sample A,plaq2T,|P2T|,plaq,g for P_2T equal-weight)\n", outbase); }
  const long round_trips = pcross / 2;
  const bool prod_tunneled = round_trips >= 5;
  char hp[512]; std::snprintf(hp, sizeof hp, "%s.histA", outbase);
  FILE* fp = std::fopen(hp, "w");
  std::fprintf(fp, "# A_bin_centre  reweighted_density  g(A)  H_vis   (beta=%g kappa=%g L=%d nplaq=%ld nprod=%ld gmax=%g)\n",
               beta, kappa, L, nplaq, nprod, g_max);
  for (int i = 0; i < nbin; ++i)
    std::fprintf(fp, "%g %g %g %ld\n", Amin + (i + 0.5) * WA.dB, Hw[i], WA.g[i], Hvis[i]);
  std::fclose(fp);
  std::printf("# production visited A[%.0f,%.0f]  prod_round_trips=%ld TUNNELED=%s\n",
              pAlo, pAhi, round_trips, prod_tunneled ? "YES" : "NO");
  std::printf("# wrote %s (g) and %s (reweighted canonical rho(A) at beta_sim=%g,kappa=%g)\n", gpath, hp, beta, kappa);
  std::printf("# DONE\n");
  return 0;
}
