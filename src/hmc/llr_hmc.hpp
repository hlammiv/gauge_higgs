#pragma once
// =====================================================================================
// LLR (density-of-states) wrapper around the validated GaugeHiggsHMC engine -- HARMONIC-RESTRAINT
// 1D-A scheme. Locates the precise first-order gauge-freezing beta_f(kappa) for SU(N)+frozen-Higgs
// (e.g. SU(2)->2T) where plain HMC CANNOT tunnel the strong bistability. The U(1) LLR (src/u1/u1_llr.hpp)
// is angle/heatbath-specific and does NOT generalize to SU(N)+general-rep; this REUSES the full HMC
// dynamics and adds only the energy accessor, a Gaussian restraint, and the Robbins-Monro a(A) solve.
//
// WHY A RESTRAINT, NOT A HARD WINDOW: a global HMC trajectory refreshes ALL link momenta and moves the
// whole field, so A jumps by >> any usable hard-window half-width -> 0 in-window acceptance and RM can't
// correct a1 (chicken-and-egg). A SMOOTH quadratic restraint V_w = (lw/2)(A-A0)^2 instead makes the gauge
// force self-correcting: beta_eff(U) = a1 + lw*(A(U)-A0) pulls A back toward A0 every kick, so trajectories
// stay near A0 and are accepted by the ordinary smooth dH. (Standard "LLR with Gaussian constraint";
// equivalent to the hard window in the small-width limit, RM still gives a1 -> d ln rho/dA at <A>=A0.)
//
//   A(U) = gauge_action<D,N>(U,1) = sum_pl (1-(1/N)ReTrU_pl)   [extensive, conjugate to beta]
// MATTER rides under its PHYSICAL dynamics at hmc.kappa (never tilted/constrained; A is phi-independent).
// beta_f = Maxwell equal-area level of the a1(e) curve, e=A/n_plaq (scripts/su2_llr_betaf.py).
// MERGE-SAFE: additive; touches nothing in the HMC engine (only sets hmc.beta around its own kicks).
// =====================================================================================
#include "hmc/gauge_higgs_hmc.hpp"
#include "hmc/gauge_link_updater.hpp"  // staple, link_dSh, expi/alg_to_mat/n_gen (heatbath reuse)
#include "action/gauge_wilson.hpp"
#include "action/scalar_higgs.hpp"
#include "measure/autocorr.hpp"     // tau_int / kSokalC for tau-adaptive K
#include "core/config.hpp"
#include <vector>
#include <algorithm>
#include <cmath>

namespace gh {

template <int D, int N>
struct LLRWindow {
  GaugeHiggsHMC<D, N>& hmc;
  std::uint64_t rmctr = 0;           // accept-RNG counter
  long traj_tot = 0, traj_acc = 0;   // HMC acceptance diagnostics
  // ---- HEATBATH path (GH_LLR_HEATBATH): local SU(2) gauge update (no nmd-24 gauge MD) + scalar-only HMC.
  bool use_heatbath = false;         // dispatch flag (set by driver from env)
  Real hb_width = 0.30; int hb_nhit = 6;   // gauge multi-hit Metropolis proposal width / hits per link
  // HARD WINDOW (GH_LLR_HARDWIN): on the LOCAL heatbath path, replace the soft (lw/2)(A-A0)^2 restraint
  // with the reference/U(1)-LLR HARD reflective window -- reject any per-link move leaving [A0-hw,A0+hw],
  // in-window weight exp(-a1*dA) only (no quadratic). The soft restraint cannot confine the unstable
  // back-bend (F''=lw-|lnrho''|<0 => saddle); the hard wall confines regardless. Soft stays the default
  // (and the only option on the global-MD path, where dA per kick >> hw makes a hard window unusable).
  bool hard_window = false;
  Real A_run = 0.0;                  // incrementally-tracked A (gauge sweep updates it; resync per RM iter)
  std::uint64_t gctr = 0, sctr = 0;  // RNG counters for the gauge sweep / scalar HMC
  // ---- 1D-B path (GH_LLR_BAXIS): window the MATTER hopping B (conjugate to kappa) at FIXED physical beta,
  // scan kappa -> kappa_f(beta). Axes swap vs 1D-A: the GAUGE rides at the physical beta (spectator, like
  // matter does in 1D-A) while an EFFECTIVE kappa a2 tilts the matter bond. B = sum_bonds Re<phi_x,D(U)phi_y>
  // = D*vol*link_energy (S_hop = -2 kappa B). a2 is built as a literal effective kappa: the gauge-sweep tilt
  // -2*a2*dB IS the physical bond delta dSh at kappa=a2, the windowed matter move runs scalar_hmc(a2), so the
  // RM-converged a2 == the kappa at which B0 is equilibrium and Maxwell(a2(b)) -> kappa_f DIRECTLY.
  bool baxis = false;                // dispatch flag (set by driver from env)
  Real beta_phys = 0.0;              // FIXED physical beta the gauge field rides at (spectator)
  Real B_run = 0.0;                  // incrementally-tracked B (gauge sweep updates it; resync per RM iter)
  // ---- 3b: windowed single-site geodesic-Metropolis matter pass. The global scalar_hmc(a2) makes a large
  // coherent move that OVERSHOOTS the tight B-box on the stiff deep-frozen branch (high eff-kappa => acc->0,
  // resid_b->0.03), so the back-bend is carried by under-sampled cells. Local geodesic moves change B by
  // O(1/vol) per site => stay in-box, sampling the frozen branch. mb_step auto-adapts toward acc~0.5.
  Real mb_step = 0.30;               // geodesic angle scale (rad); GH_LLR_MBSTEP, then per-cell auto-adapted
  int  n_mloc  = 4;                  // local matter sweeps per 1D-B trajectory; GH_LLR_NMLOC
  bool mb_adapt = true;              // adapt mb_step only in the RM FIND phase (frozen in AVERAGE -> bal. ok)
  double mloc_asum = 0.0; long mloc_an = 0;   // local-matter acceptance accumulator (acc_matter diagnostic)
  // ---- 1D-A SEAM FIX (GH_LLR_MEQUIL): per-cell matter equilibration. In 1D-A the matter phi only rides the
  // HMC trajectories; in the GAP cells (cold pass walked PAST the transition, or hot pass below it) the
  // carried-over matter is in the WRONG basin and the HMC cannot relax it within NRM -> B sits at the wrong
  // conditional value -> a1 biased -> beta_f drifts with NRM (the 1.91->1.54 seam). FIX: after windowing A,
  // run n_mequil broad sphere-Metropolis sweeps on phi (changes B freely at FIXED U -> A unchanged) so the
  // matter relaxes to its conditional equilibrium at the windowed A BEFORE the RM accumulates a1. The broad
  // move is verified to sweep B's full range (the matter "already mixes"), so this nulls the seam.
  int  n_mequil   = 0;               // # broad matter sweeps per cell seed (GH_LLR_MEQUIL); 0 = off (old behavior)
  Real mequil_w   = 0.1;             // broad sphere-Metropolis width (GH_LLR_MEQUIL_W)
  std::uint64_t mqctr = 0;           // RNG counter for the matter-equilibration sweeps
  // ---- 1D-A SEAM FIX #2 (GH_LLR_COSET): the NONLOCAL barrier-interior mixer. The matter-equilibration
  // sweep (n_mequil) decorrelates phi but leaves the GAUGE stuck: in the gap cells the local multi-hit
  // Metropolis cannot hop between the degenerate mixed configs at ~fixed A (they are separated by the
  // ~kappa hopping cost of the off-2T path), so a1 echoes whichever sub-basin the seed fell into -> huge
  // seed-scatter (the barrier "seam"). This is the SAME wall the muca's large-kappa A-crosser defeats.
  // Ported here: U(s,mu) -> Omega(s)^dag g Omega(s) U(s,mu), g uniform over the |2T|=24 group, Omega(s)
  // aligning phi_s to the 2T-singlet VEV. In the local matter frame this is h -> g h, matter-invariant BY
  // CONSTRUCTION (dS_h ~ 0), so it jumps between the cosets FREELY and makes the gap cells ERGODIC ->
  // collapses the seam scatter AND removes the which-basin bias (unlike finer cells, which only shrink
  // scatter). Symmetric proposal (g,g^-1 both in 2T) -> exact Metropolis on the LLR weight (a1 tilt +
  // hard/soft window). N==2 only; NO-OP unless the driver sets coset_G (so all other reps are unaffected).
  int n_coset = 0;                                   // # coset sweeps per heatbath traj (GH_LLR_COSET); 0 = off
  const std::vector<Cmat<N>>* coset_G = nullptr;     // the |2T|=24 group elements (driver-owned)
  const DVec* coset_vev = nullptr;                   // the 2T-singlet VEV (driver-owned)
  std::uint64_t cctr = 0;                            // RNG counter for the coset sweeps

  explicit LLRWindow(GaugeHiggsHMC<D, N>& h) : hmc(h) {}

  // Extensive bistable gauge energy (conjugate to beta).
  Real A() const { return gauge_action<D, N>(hmc.U, 1.0); }
  // Extensive matter hopping B = sum_bonds Re<phi_x, D(U) phi_y> = D*vol*link_energy (conjugate to kappa).
  Real B_extensive() const {
    return static_cast<Real>(D) * static_cast<Real>(hmc.lat.vol) * link_energy<D, N>(hmc.phi, hmc.U, *hmc.rep);
  }

  Real S_matter() const {
    return hmc.potential ? scalar_action<D, N>(hmc.phi, hmc.U, *hmc.rep, hmc.kappa, *hmc.potential)
                         : scalar_action<D, N>(hmc.phi, hmc.U, *hmc.rep, hmc.kappa, hmc.lambda);
  }
  // Full restrained Hamiltonian: kinetic + a1*A + (lw/2)(A-A0)^2 + S_matter(kappa).
  Real Hrestr(Real a1, Real A0, Real lw) const {
    const Real Av = A();
    return hmc.P.kinetic() + hmc.pi.kinetic()
         + a1 * Av + 0.5 * lw * (Av - A0) * (Av - A0) + S_matter();
  }

  // Omelyan-2MN MD with the restraint folded into the gauge force: before EACH kick, set the engine's
  // beta to beta_eff = a1 + lw*(A-A0) so its gauge force = grad[a1*A + (lw/2)(A-A0)^2]. Matter force
  // uses hmc.kappa (physical) inside the same kick. Reproduces the engine's integrator structure.
  void md_restrained(Real a1, Real A0, Real lw) {
    const Real lam = kOmelyanLambda;
    const Real eps = hmc.tau / hmc.nmd;
    auto set_beta = [&] { hmc.beta = a1 + lw * (A() - A0); };
    set_beta(); hmc.kick(lam * eps);
    for (int i = 0; i < hmc.nmd; ++i) {
      hmc.drift(0.5 * eps);
      set_beta(); hmc.kick((1.0 - 2.0 * lam) * eps);
      hmc.drift(0.5 * eps);
      set_beta(); hmc.kick((i != hmc.nmd - 1 ? 2.0 * lam : lam) * eps);
    }
  }

  // One restrained HMC trajectory. Accept by the smooth restrained dH (no hard window rejection).
  bool restrained_traj(Real a1, Real A0, Real lw) {
    hmc.refresh_momenta();                       // keys off hmc.traj_count -> MUST advance it per traj
    std::vector<Cmat<N>> U_save = hmc.U.u;
    std::vector<Complex> phi_save = hmc.phi.data;
    const Real Hi = Hrestr(a1, A0, lw);
    md_restrained(a1, A0, lw);
    if (hmc.reunit_each_traj) hmc.U.reunitarize_all();
    const Real Hf = Hrestr(a1, A0, lw);
    const Real dH = Hf - Hi;
    ++traj_tot;
    const double r = hmc.rng.uniform(Rng::key(0x77, rmctr++));
    const bool acc = (dH <= 0.0) || (r < std::exp(-dH));
    if (acc) ++traj_acc; else { hmc.U.u = U_save; hmc.phi.data = phi_save; }
    ++hmc.traj_count;                            // advance the momentum-refresh RNG key (fresh momenta next traj)
    return acc;
  }

  // Seed: run nseed trajectories to pull A toward A0 from wherever it is (heatbath or restraint path).
  void seed(Real a1, Real A0, Real lw, Real hw, Real kappa, int nseed, bool baxis_ = false) {
    if (baxis_) {                                                  // 1D-B: a1 is the effective kappa, A0 is B0
      B_run = B_extensive();
      for (int i = 0; i < 300 && std::abs(B_run - A0) > hw; ++i) { // drive B into [B0-hw,B0+hw]
        scalar_hmc(a1);                                            // equilibrate phi at eff-kappa a1 -> B ~ B0
        B_run = B_extensive();
        gauge_sweep_llrB(a1, A0, hw, /*driveIn=*/true, gctr++);    // greedy gauge nudge toward B0
      }
      for (int i = 0; i < nseed; ++i) heatbath_traj_B(a1, A0, hw);
      hmc.U.reunitarize_all(); B_run = B_extensive();              // kill accumulated drift
      return;
    }
    hmc.kappa = kappa;
    if (use_heatbath) {
      A_run = A();                                                 // resync incremental tracker at cell start
      if (hard_window)                                            // pull A into [A0-hw,A0+hw] first (greedy)
        for (int i = 0; i < 300 && std::abs(A_run - A0) > hw; ++i)
          gauge_sweep_llr(a1, A0, lw, hw, /*driveIn=*/true, gctr++);
      equilibrate_matter();                                        // SEAM FIX: relax phi at the windowed A
      for (int i = 0; i < nseed; ++i) heatbath_traj(a1, A0, lw, hw, kappa);
      hmc.U.reunitarize_all(); A_run = A();                        // kill accumulated drift
    } else {
      equilibrate_matter();                                        // SEAM FIX (restraint path too)
      for (int i = 0; i < nseed; ++i) restrained_traj(a1, A0, lw);
    }
  }

  // SEAM FIX: relax the matter to its conditional equilibrium at the (already-windowed) gauge field. Broad
  // sphere-Metropolis on phi only -> changes B freely, leaves U (hence A) untouched. No-op when n_mequil==0.
  void equilibrate_matter() {
    for (int i = 0; i < n_mequil; ++i) hmc.broad_metro_sweep(Rng::key(0x71E, mqctr++), mequil_w);
  }

  // Robbins-Monro solve for a1(A0): pin <A>=A0. Step 12/(W^2 (m+1)). tau-ADAPTIVE K (item 1):
  // the RM block-average window K is sized PER CELL from this cell's autocorrelation -- but tau MUST be
  // measured DURING the RM at the converging a1, NOT from the seed (the seed runs at the off-branch
  // bracket a1, so the unstable back-bending cells look white-noise there and get fatally under-sampled,
  // biasing beta_f -- the gate caught exactly this). So: run a short full-Kmax WARMUP collecting the A
  // series at the (now near-converged) a1, estimate tau, then K_use = clamp(ceil(c*tau), Kfloor, Kmax)
  // for the remaining iterations. White-noise cells drop to Kfloor; back-bending cells keep ~Kmax.
  // K is the tracking window of CONTINUOUS RM -> trades variance for cost, does NOT bias the a1 fixed pt.
  // TWO-PHASE RM (item 3): the bare 12/(W^2 (m+1)) harmonic gain decays too fast to close the gap from
  // the far cold/hot bracket a1 at L=8 -> under-convergence (the kappa=5 beta_f outlier; resid_e does NOT
  // catch it -- the restraint pins <A>~A0 while a1 is still off). Split into a FIND phase (slow 1/sqrt(m)
  // decay -> fast approach from the bracket; the 12/W^2 factor is the window-variance slope-normalization
  // = L-adaptive, so it does NOT diverge) then an AVERAGE phase (fresh 1/m' clock) returning the
  // Polyak-Ruppert tail-AVERAGED a1 (noise reduction, free). K-adaptation (item 1) is done at the
  // find->average boundary so tau is measured at the CONVERGED a1 (avoids the off-branch under-sampling
  // the gate caught). Net: faster, unbiased, and de-noises beta_f.
  Real rm_solve(Real A0, Real hw, Real lw, Real a1_0, Real kappa, int Kmax, int NRM,
                int Kfloor, bool adaptive,
                double* acc_hmc = nullptr, double* resid = nullptr, double* meanA_out = nullptr,
                int* Kused_out = nullptr, bool baxis_ = false) {
    hmc.kappa = kappa;
    const Real W = 2.0 * hw;
    const Real g0 = 12.0 / (W * W);                               // window-variance slope normalization
    const int n_find = std::max(1, NRM / 2);                      // FIND phase length (then AVERAGE)
    Real a1 = a1_0;
    Real sumr = 0, sumA = 0, a1sum = 0; int nt = 0, a1n = 0;
    const long t0 = traj_tot, a0 = traj_acc;
    int K_use = Kmax;
    std::vector<Real> Abuf;                                        // FIND-phase A-series (converged-a1 tau)
    if (baxis_) { mloc_asum = 0.0; mloc_an = 0; }                  // reset local-matter acceptance accumulator
    for (int m = 0; m < NRM; ++m) {
      if (baxis_) mb_adapt = (m < n_find);                         // freeze step in AVERAGE phase (bal. ok)
      Real s = 0;
      for (int k = 0; k < K_use; ++k) {
        Real Ak;
        if (baxis_)            { heatbath_traj_B(a1, A0, hw);          Ak = B_run; }
        else if (use_heatbath) { heatbath_traj(a1, A0, lw, hw, kappa); Ak = A_run; }
        else                   { restrained_traj(a1, A0, lw);         Ak = A(); }
        s += Ak; if (adaptive && m < n_find) Abuf.push_back(Ak);
      }
      if (baxis_)            { hmc.U.reunitarize_all(); B_run = B_extensive(); }  // resync per RM iter
      else if (use_heatbath) { hmc.U.reunitarize_all(); A_run = A(); }            // (kills drift)
      const Real meanA = s / K_use;
      const Real g = (m < n_find) ? g0 / std::sqrt(static_cast<Real>(m + 1))   // FIND: slow sqrt decay
                                  : g0 / static_cast<Real>(m - n_find + 1);    // AVERAGE: fresh 1/m' clock
      // B-axis sign FLIP: increasing eff-kappa RAISES <B> (weight exp(+2 a2 B)), opposite to beta lowering <A>.
      a1 += (baxis_ ? -1.0 : 1.0) * g * (meanA - A0);
      if (adaptive && m + 1 == n_find) {                          // adapt K at the CONVERGED a1 (on-branch tau)
        const Real tau = tau_int(Abuf);
        K_use = std::max(Kfloor, std::min(Kmax, static_cast<int>(std::ceil(kSokalC * tau))));
      }
      if (m >= n_find) { a1sum += a1; ++a1n; }                    // Polyak-Ruppert tail-average of a1
      if (m >= n_find) { sumr += (meanA - A0) * (meanA - A0); sumA += meanA; ++nt; }
    }
    if (acc_hmc) {
      if (baxis_) { *acc_hmc = mloc_an ? mloc_asum / static_cast<double>(mloc_an) : 0.0; }  // mean local accept
      else { const long dt = traj_tot - t0, da = traj_acc - a0; *acc_hmc = dt ? double(da) / double(dt) : 0.0; }
    }
    if (resid)    *resid    = nt ? std::sqrt(sumr / nt) : 0.0;
    if (meanA_out) *meanA_out = nt ? sumA / nt : (baxis_ ? B_extensive() : A());
    if (Kused_out) *Kused_out = K_use;
    return a1n ? a1sum / a1n : a1;                                 // tail-averaged a1
  }

  // ---- SLAB-FLIP barrier crosser (GH_LLR_SLABFLIP): the order-parameter-PRESERVING nonlocal move.
  // Unlike the coset jump (which symmetrizes the 2T orientation = the order parameter, so it convexifies and
  // DESTROYS the first-order loop), this rotates a whole spatial SLAB of crossing-links by ONE coherent
  // random SU(2) g. That coherently disturbs the ordered/disordered domain structure straddling the slab --
  // an interface-scale collective move that can nucleate/shift a domain wall -- WITHOUT touching the 2T
  // orientation. Proposal is symmetric (g drawn width-w, g^-1 equally likely) => exact Metropolis on the LLR
  // weight (a1*dA + dSh, hard/soft window). n_slab attempts/traj; returns acceptance (empirical: does a
  // collective move cross the L=6 strong-first-order barrier, or is the acceptance wall fundamental?).
  int n_slab = 0; Real slab_w = 0.5; std::uint64_t sfctr = 0;
  double slab_acc_sum = 0.0; long slab_acc_n = 0;               // slab-flip acceptance diagnostic
  double slab_flip_llr(Real a1, Real A0, Real lw, Real hw, std::uint64_t sweepid) {
    long acc = 0, tot = 0;
    const Real Alo = A0 - hw, Ahi = A0 + hw;
    for (int att = 0; att < n_slab; ++att, ++tot) {
      const int nu = static_cast<int>(hmc.rng.uniform(Rng::key(0x5B01, sweepid, att, 0)) * D) % D;  // slab normal
      const int c  = static_cast<int>(hmc.rng.uniform(Rng::key(0x5B02, sweepid, att, 1)) * hmc.lat.L[nu]) % hmc.lat.L[nu];
      AlgVec<N> gv{};                                                 // one coherent random SU(2) for the whole slab
      for (int a = 0; a < n_gen<N>(); ++a)
        gv[a] = slab_w * hmc.rng.gauss(Rng::key(0x5B03, sweepid, att, static_cast<std::uint64_t>(a)));
      const Cmat<N> g = expi<N>(alg_to_mat<N>(gv));
      // gather the crossing links U_nu(s) with x_nu==c; rotate U -> g U; accumulate exact dA (Wilson) + dSh.
      Real dA = 0, dSh = 0;
      std::vector<std::int64_t> sites;
      std::array<int, D> x{};
      for (std::int64_t s = 0; s < hmc.lat.vol; ++s) {
        hmc.lat.coords(s, x);
        if (x[nu] != c) continue;
        sites.push_back(s);
        const Cmat<N> Uo = hmc.U(s, nu), Up = g * Uo;
        const Cmat<N> Sig = staple<D, N>(hmc.U, s, nu);
        Cmat<N> dU = Up; dU -= Uo;
        dA += -(1.0 / N) * reTrProd(dU, Sig);
        const std::int64_t y = hmc.lat.neighbor_fwd(s, nu);
        const DVec px = hmc.phi.get(s), py = hmc.phi.get(y);
        dSh += -2.0 * hmc.kappa * (dot(px, hmc.rep->rotate(Up, py)).real() - dot(px, hmc.rep->rotate(Uo, py)).real());
      }
      const Real An = A_run + dA;
      const double r = hmc.rng.uniform(Rng::key(0x5B04, sweepid, att, 2));
      bool accept;
      if (hard_window) { accept = (An >= Alo && An <= Ahi) && ((a1 * dA + dSh) <= 0.0 || r < std::exp(-(a1 * dA + dSh))); }
      else { const Real beff = a1 + lw * (A_run - A0); const Real dS = beff * dA + 0.5 * lw * dA * dA + dSh;
             accept = (dS <= 0.0 || r < std::exp(-dS)); }
      if (accept) { for (std::int64_t s : sites) { Cmat<N> Up = g * hmc.U(s, nu); reunitarize<N>(Up); hmc.U(s, nu) = Up; } A_run = An; ++acc; }
    }
    return tot ? double(acc) / double(tot) : 0.0;
  }

  // ============================ HEATBATH PATH (GH_LLR_HEATBATH) ============================
  // Replaces the nmd-24 gauge MD with a cheap LOCAL SU(2) gauge sweep (multi-hit Metropolis on the
  // LLR-tilted+restrained gauge action, matter at physical kappa) + a SCALAR-ONLY HMC for phi (links
  // fixed -> A unchanged). Reuses staple/expi/link_dSh from gauge_link_updater. A_run tracked
  // incrementally (resynced per RM iteration). ~24x cheaper on the gauge sector (1 sweep vs 24 force
  // evals) -> targets the ~50% gauge cost; same first-order beta_f (validated vs the restraint path).

  // One LLR-tilted local gauge Metropolis sweep. Effective gauge action = a1*A + (lw/2)(A-A0)^2; per
  // link the change is dSg = beta_eff*dA + (lw/2)dA^2, beta_eff = a1 + lw*(A_run-A0); plus the physical
  // matter-bond change dSh = -2 kappa Re[phi_x^dag (D(Up)-D(Uo)) phi_y]. A_run updated on accept.
  double gauge_sweep_llr(Real a1, Real A0, Real lw, Real hw, bool driveIn, std::uint64_t sweepid) {
    long acc = 0, tot = 0;
    const Real Alo = A0 - hw, Ahi = A0 + hw;                        // hard-window edges (if hard_window)
    for (std::int64_t s = 0; s < hmc.lat.vol; ++s)
      for (int mu = 0; mu < D; ++mu) {
        const Cmat<N> Sig = staple<D, N>(hmc.U, s, mu);
        const std::int64_t y = hmc.lat.neighbor_fwd(s, mu);
        const DVec px = hmc.phi.get(s), py = hmc.phi.get(y);
        for (int hh = 0; hh < hb_nhit; ++hh) {
          AlgVec<N> g{};
          for (int a = 0; a < n_gen<N>(); ++a)
            g[a] = hb_width * hmc.rng.gauss(Rng::key(0xB1A7, sweepid, s, mu,
                                                     static_cast<std::uint64_t>(a) * 64 + hh));
          const Cmat<N> Uo = hmc.U(s, mu);
          const Cmat<N> Up = expi<N>(alg_to_mat<N>(g)) * Uo;
          Cmat<N> dU = Up; dU -= Uo;
          const Real dA  = -(1.0 / N) * reTrProd(dU, Sig);          // A change (beta=1, extensive)
          const Real An  = A_run + dA;
          const Real dSh = -2.0 * hmc.kappa * (dot(px, hmc.rep->rotate(Up, py)).real()
                                             - dot(px, hmc.rep->rotate(Uo, py)).real());
          const double r = hmc.rng.uniform(Rng::key(0xB1A8, sweepid, s, mu, hh));
          bool accept;
          if (hard_window) {                                       // ----- HARD reflective window -----
            const bool inbox_now = (A_run >= Alo && A_run <= Ahi);
            const bool inbox_new = (An >= Alo && An <= Ahi);
            if (driveIn && !inbox_now) {                           // seeding: greedy pull toward A0
              accept = (std::abs(An - A0) < std::abs(A_run - A0));
            } else if (inbox_new) {                               // PURE hard window: exp(-a1*dA - dSh).
              // No soft (lw) term -- a harmonic restraint MASKS a1 (it holds <A>=A0 by force, so the RM
              // signal <A>-A0 -> 0 regardless of whether a1 is the true microcanonical value -> a1 just
              // echoes the seed). The wall alone defines the constrained ensemble; the RM then determines
              // a1 PURELY from the tilt requirement <A>=A0, so it can resolve the back-bend. With a good
              // (interpolated) seed the 12/W^2 gain is a Newton step => converges in O(few) iters.
              const Real dS = a1 * dA + dSh;
              accept = (dS <= 0.0 || r < std::exp(-dS));
            } else {
              accept = false;                                     // proposal leaves the box -> reject (wall)
            }
          } else {                                                // ----- SOFT harmonic restraint -----
            const Real beff = a1 + lw * (A_run - A0);
            const Real dSg = beff * dA + 0.5 * lw * dA * dA;       // d[a1*A + (lw/2)(A-A0)^2]
            const Real dS = dSg + dSh;
            accept = (dS <= 0.0 || r < std::exp(-dS));
          }
          if (accept) { hmc.U(s, mu) = Up; A_run = An; ++acc; }
          ++tot;
        }
      }
    return tot ? double(acc) / double(tot) : 0.0;
  }

  // One LLR-restrained 2T-COSET sweep: the nonlocal barrier-interior mixer. Proposal is the muca A-crosser
  // U(s,mu) -> Omega(s)^dag g Omega(s) U(s,mu) (g uniform over the |2T|=24 group, Omega aligns phi_s to the
  // singlet VEV), but ACCEPTED on the SAME LLR weight as gauge_sweep_llr -- hard window: exp(-a1*dA - dSh)
  // inside [A0-hw,A0+hw]; soft restraint: exp(-(beff*dA + (lw/2)dA^2 + dSh)). A_run tracked incrementally.
  // phi is FIXED during the sweep so Omega(s) is precomputed once. This connects the degenerate mixed
  // states at fixed A that the local sweep cannot reach, so the gap-cell a1 stops echoing the seed basin.
  double coset_sweep_llr(Real a1, Real A0, Real lw, Real hw, std::uint64_t sweepid) {
    if (!coset_G || !coset_vev || coset_G->empty()) return -1.0;   // NO-OP unless the driver wired the group
    const int ng = static_cast<int>(coset_G->size());
    std::vector<Cmat<N>> Om(hmc.lat.vol);                          // phi FIXED -> precompute Omega(s) once
    #pragma omp parallel for schedule(dynamic, 64)
    for (std::int64_t s = 0; s < hmc.lat.vol; ++s)
      Om[s] = align_to_vev<N>(hmc.phi.get(s), *coset_vev, *hmc.rep);
    long acc = 0, tot = 0;
    const Real Alo = A0 - hw, Ahi = A0 + hw;                        // hard-window edges (if hard_window)
    for (std::int64_t s = 0; s < hmc.lat.vol; ++s)
      for (int mu = 0; mu < D; ++mu) {
        const Cmat<N> Uo = hmc.U(s, mu);
        int gi = static_cast<int>(hmc.rng.uniform(Rng::key(0xC051, sweepid, s, mu)) * ng);
        if (gi >= ng) gi = ng - 1;
        Cmat<N> Up = Om[s].dagger() * (*coset_G)[gi] * Om[s] * Uo;  // U -> Omega^dag g Omega U
        reunitarize<N>(Up);                                        // g_eff*Uo carries ~1e-15 roundoff
        const Cmat<N> Sig = staple<D, N>(hmc.U, s, mu);
        Cmat<N> dU = Up; dU -= Uo;
        const Real dA = -(1.0 / N) * reTrProd(dU, Sig);            // A change (beta=1, extensive)
        const Real An = A_run + dA;
        const std::int64_t y = hmc.lat.neighbor_fwd(s, mu);
        const DVec px = hmc.phi.get(s), py = hmc.phi.get(y);
        const Real dSh = -2.0 * hmc.kappa * (dot(px, hmc.rep->rotate(Up, py)).real()   // ~0 by construction
                                           - dot(px, hmc.rep->rotate(Uo, py)).real()); // (kept exact)
        const double r = hmc.rng.uniform(Rng::key(0xC052, sweepid, s, mu));
        bool accept;
        if (hard_window) {                                         // ----- HARD reflective window -----
          const bool inbox_new = (An >= Alo && An <= Ahi);
          if (inbox_new) { const Real dS = a1 * dA + dSh; accept = (dS <= 0.0 || r < std::exp(-dS)); }
          else            accept = false;                          // leaves the box -> reject (wall)
        } else {                                                   // ----- SOFT harmonic restraint -----
          const Real beff = a1 + lw * (A_run - A0);
          const Real dSg  = beff * dA + 0.5 * lw * dA * dA;        // d[a1*A + (lw/2)(A-A0)^2]
          const Real dS   = dSg + dSh;
          accept = (dS <= 0.0 || r < std::exp(-dS));
        }
        if (accept) { hmc.U(s, mu) = Up; A_run = An; ++acc; }
        ++tot;
      }
    return tot ? double(acc) / double(tot) : 0.0;
  }

  // Scalar-only HMC at physical kappa (links FIXED -> A invariant). Omelyan on (phi,pi) using the
  // engine's scalar_force + geodesic drift (frozen) / linear drift. Accept on the matter dH only.
  bool scalar_hmc(Real kappa) {
    hmc.kappa = kappa;
    hmc.pi.gaussian(hmc.rng, Rng::key(0xB1C0, sctr), hmc.rep->real);
    if (hmc.frozen_phi) hmc.project_pi_tangent();
    std::vector<Complex> phi_save = hmc.phi.data;
    const Real Hi = hmc.pi.kinetic() + S_matter();
    const Real lam = kOmelyanLambda, eps = hmc.tau / hmc.nmd;
    auto kick_s = [&](Real e) {
      if (hmc.potential) scalar_force<D, N>(hmc.phi, hmc.U, *hmc.rep, kappa, *hmc.potential, hmc.Fphi);
      else               scalar_force<D, N>(hmc.phi, hmc.U, *hmc.rep, kappa, hmc.lambda, hmc.Fphi);
      for (std::size_t i = 0; i < hmc.pi.data.size(); ++i) hmc.pi.data[i] += Complex(e, 0) * hmc.Fphi.data[i];
      if (hmc.frozen_phi) hmc.project_pi_tangent();
    };
    auto drift_s = [&](Real e) {
      if (hmc.frozen_phi) hmc.geodesic_drift(e);
      else for (std::size_t i = 0; i < hmc.phi.data.size(); ++i) hmc.phi.data[i] += Complex(e, 0) * hmc.pi.data[i];
    };
    kick_s(lam * eps);
    for (int i = 0; i < hmc.nmd; ++i) {
      drift_s(0.5 * eps); kick_s((1.0 - 2.0 * lam) * eps);
      drift_s(0.5 * eps); kick_s((i != hmc.nmd - 1 ? 2.0 * lam : lam) * eps);
    }
    const Real Hf = hmc.pi.kinetic() + S_matter();
    ++sctr;
    const double r = hmc.rng.uniform(Rng::key(0xB1C1, sctr));
    if ((Hf - Hi) <= 0.0 || r < std::exp(-(Hf - Hi))) return true;
    hmc.phi.data = phi_save; return false;                          // reject -> A still unchanged
  }

  // One heatbath "trajectory": a gauge sweep + a scalar-only HMC. A_run tracks the gauge sweep.
  // acc_hmc diagnostic = the scalar-HMC acceptance (the matter-sector health metric).
  void heatbath_traj(Real a1, Real A0, Real lw, Real hw, Real kappa) {
    hmc.kappa = kappa;
    gauge_sweep_llr(a1, A0, lw, hw, /*driveIn=*/false, gctr++);
    for (int c = 0; c < n_coset; ++c)                            // NONLOCAL barrier-interior mixer (seam cure)
      coset_sweep_llr(a1, A0, lw, hw, cctr++);
    if (n_slab) slab_acc_sum += slab_flip_llr(a1, A0, lw, hw, sfctr++), ++slab_acc_n;  // barrier-crosser diag
    if (scalar_hmc(kappa)) ++traj_acc;
    ++traj_tot;
  }

  // ============================ 1D-B PATH (GH_LLR_BAXIS) ============================
  // Mirror of the heatbath path with the axes swapped: window the matter hopping B at fixed physical beta,
  // tilt the matter bond by an EFFECTIVE kappa a2. One LLR-tilted local gauge sweep -- the gauge link rides
  // at beta_phys (spectator, no A window) while the matter bond is tilted by a2 and B is hard-windowed:
  // in-box dS = beta_phys*dA - 2*a2*dB, where -2*a2*dB IS the physical bond delta dSh evaluated at kappa=a2
  // (so a2 is a literal effective kappa). dB = direct bond change (NOT -dSh/kappa). B_run updated on accept.
  double gauge_sweep_llrB(Real a2, Real B0, Real hw, bool driveIn, std::uint64_t sweepid) {
    long acc = 0, tot = 0;
    const Real Blo = B0 - hw, Bhi = B0 + hw;                        // hard-window edges (B-axis)
    for (std::int64_t s = 0; s < hmc.lat.vol; ++s)
      for (int mu = 0; mu < D; ++mu) {
        const Cmat<N> Sig = staple<D, N>(hmc.U, s, mu);
        const std::int64_t y = hmc.lat.neighbor_fwd(s, mu);
        const DVec px = hmc.phi.get(s), py = hmc.phi.get(y);
        for (int hh = 0; hh < hb_nhit; ++hh) {
          AlgVec<N> g{};
          for (int a = 0; a < n_gen<N>(); ++a)
            g[a] = hb_width * hmc.rng.gauss(Rng::key(0xB2A7, sweepid, s, mu,
                                                     static_cast<std::uint64_t>(a) * 64 + hh));
          const Cmat<N> Uo = hmc.U(s, mu);
          const Cmat<N> Up = expi<N>(alg_to_mat<N>(g)) * Uo;
          Cmat<N> dU = Up; dU -= Uo;
          const Real dA = -(1.0 / N) * reTrProd(dU, Sig);            // spectator gauge action change (beta=1)
          const Real dB = dot(px, hmc.rep->rotate(Up, py)).real()    // DIRECT bond change (the dSh bracket)
                        - dot(px, hmc.rep->rotate(Uo, py)).real();
          const Real Bn = B_run + dB;
          const double r = hmc.rng.uniform(Rng::key(0xB2A8, sweepid, s, mu, hh));
          bool accept;
          const bool inbox_now = (B_run >= Blo && B_run <= Bhi);
          const bool inbox_new = (Bn >= Blo && Bn <= Bhi);
          if (driveIn && !inbox_now) {                              // seeding: greedy pull toward B0
            accept = (std::abs(Bn - B0) < std::abs(B_run - B0));
          } else if (inbox_new) {                                   // tilted-matter + spectator-gauge weight
            const Real dS = beta_phys * dA - 2.0 * a2 * dB;
            accept = (dS <= 0.0 || r < std::exp(-dS));
          } else {
            accept = false;                                         // proposal leaves the B box -> reject (wall)
          }
          if (accept) { hmc.U(s, mu) = Up; B_run = Bn; ++acc; }
          ++tot;
        }
      }
    return tot ? double(acc) / double(tot) : 0.0;
  }

  // Windowed matter move: equilibrate phi at the EFFECTIVE kappa a2 (links FIXED -> A,beta irrelevant), then
  // REJECT if the trajectory pushed B out of [B0-hw,B0+hw]. Direct analogue of u1 update_constrained2d's
  // matter pass. scalar_hmc already saves/restores ONLY phi.data, so we keep our own pre-move copy to undo a
  // box-violating ACCEPT. Returns the (box-passed) scalar-HMC acceptance; B_run resynced to the kept config.
  bool scalar_box(Real a2, Real B0, Real hw) {
    std::vector<Complex> phi_save = hmc.phi.data;                    // pre-move config
    const bool acc = scalar_hmc(a2);                                 // moves phi at eff-kappa a2; U untouched
    if (!acc) { B_run = B_extensive(); return false; }               // scalar_hmc already restored phi
    const Real Bn = B_extensive();
    if (Bn >= B0 - hw && Bn <= B0 + hw) { B_run = Bn; return true; } // in box -> keep
    hmc.phi.data = phi_save; B_run = B_extensive();                  // box violation -> undo
    return false;
  }

  // 3b: ONE windowed single-site geodesic-Metropolis sweep of the matter field at effective kappa a2.
  // Each site s moves ON its own unit sphere (|phi|=1 preserved exactly) by a small geodesic step, so the
  // induced dB is O(1/vol) and the move stays inside the tight B-box even on the stiff deep-frozen branch
  // (where the global scalar_hmc overshoots). The only B-coupling of site s is through the 2D bonds touching
  // it: local field h_s = sum_mu [ D(U_mu(s)) phi_{s+mu} + D(U_mu(s-mu))^dag phi_{s-mu} ], and B_s=Re<phi_s,h_s>
  // is LINEAR in phi_s, so dB = Re<phi'_s - phi_s, h_s> exactly. Metropolis weight dS = -2 a2 dB + dV(on-site),
  // hard in-box guard on B_run. Symmetric geodesic proposal phi' = cos(t) phi_s + sin(t) eta_hat with t~N(0,step^2)
  // and eta_hat uniform on the tangent sphere {Re<phi_s,eta>=0} => plain Metropolis (no proposal Jacobian).
  double matter_local_B(Real a2, Real B0, Real hw, std::uint64_t sweepid) {
    const int d = hmc.phi.d;
    const Real Blo = B0 - hw, Bhi = B0 + hw;
    long acc = 0, tot = 0;
    for (std::int64_t s = 0; s < hmc.lat.vol; ++s) {
      DVec h(d);                                                      // local field h_s (all 2D bonds at s)
      for (int mu = 0; mu < D; ++mu) {
        const DVec Df = hmc.rep->rotate(hmc.U(s, mu), hmc.phi.get(hmc.lat.neighbor_fwd(s, mu)));
        const std::int64_t yb = hmc.lat.neighbor_bwd(s, mu);
        const DVec Db = hmc.rep->rotate_dag(hmc.U(yb, mu), hmc.phi.get(yb));
        for (int k = 0; k < d; ++k) h(k) += Df(k) + Db(k);
      }
      const DVec phi_s = hmc.phi.get(s);
      DVec xi(d);                                                     // isotropic Gaussian proposal direction
      for (int k = 0; k < d; ++k) {
        const Real re = hmc.rng.gauss(Rng::key(0xB3C0, sweepid, s, static_cast<std::uint64_t>(2 * k)));
        const Real im = hmc.rep->real ? 0.0
                       : hmc.rng.gauss(Rng::key(0xB3C0, sweepid, s, static_cast<std::uint64_t>(2 * k + 1)));
        xi(k) = Complex(re, im);
      }
      const Real rxi = dot(phi_s, xi).real();                         // radial component (|phi_s|^2 = 1)
      DVec eta(d); Real en2 = 0;
      for (int k = 0; k < d; ++k) { eta(k) = xi(k) - rxi * phi_s(k); en2 += std::norm(eta(k)); }
      ++tot;
      if (en2 < 1e-24) continue;
      const Real inv = 1.0 / std::sqrt(en2);                          // eta_hat = unit tangent
      const Real t = mb_step * hmc.rng.gauss(Rng::key(0xB3C1, sweepid, s, 0));
      const Real ct = std::cos(t), st = std::sin(t) * inv;
      DVec phin(d); Real dB = 0;
      for (int k = 0; k < d; ++k) {
        phin(k) = ct * phi_s(k) + st * eta(k);                        // |phin| = 1 exactly (eta _|_ phi_s)
        dB += (std::conj(phin(k) - phi_s(k)) * h(k)).real();
      }
      const Real Bn = B_run + dB;
      if (Bn < Blo || Bn > Bhi) continue;                            // wall: leaves the B box -> reject
      const Real dV = hmc.potential ? hmc.potential->value(phin) - hmc.potential->value(phi_s) : 0.0;
      const Real dS = -2.0 * a2 * dB + dV;
      const double r = hmc.rng.uniform(Rng::key(0xB3C2, sweepid, s, 0));
      if (dS <= 0.0 || r < std::exp(-dS)) { hmc.phi.set(s, phin); B_run = Bn; ++acc; }
    }
    return tot ? double(acc) / double(tot) : 0.0;
  }

  // One 1D-B "trajectory": a tilted spectator-gauge sweep (B hard-windowed) + n_mloc local matter sweeps.
  // The local pass replaces the box-overshooting global scalar_box on the stiff frozen branch; mb_step is
  // nudged toward acc~0.5 each trajectory (Robbins-Monro on the step size, harmless to detailed balance
  // over the RM AVERAGE phase since it converges; kept mild so it is effectively frozen by the average leg).
  void heatbath_traj_B(Real a2, Real B0, Real hw) {
    gauge_sweep_llrB(a2, B0, hw, /*driveIn=*/false, gctr++);
    double al = 0.0;
    for (int i = 0; i < n_mloc; ++i) al += matter_local_B(a2, B0, hw, sctr++);
    al /= std::max(1, n_mloc);
    if (mb_adapt) {                                                  // adapt toward ~50% accept (FIND phase only)
      mb_step *= std::exp(0.10 * (al - 0.5));
      if (mb_step < 1e-3) mb_step = 1e-3;
      if (mb_step > 1.5) mb_step = 1.5;
    }
    mloc_asum += al; ++mloc_an;                                       // acc_matter diagnostic accumulator
    if (al > 0.5) ++traj_acc;
    ++traj_tot;
  }

  // ====================== 2D PATH (GH_LLR_2D): joint rho(A,B) ======================
  // The cheapest decisive 2D test: window the gauge action A AND the matter hopping B SIMULTANEOUSLY.
  // a1 = RM gauge tilt (conjugate to A, replaces beta), a2 = RM matter tilt (conjugate to B, replaces kappa).
  // Gauge move: hard window on BOTH A and B; in-box weight exp(-(a1 dA - 2 a2 dB)) (= the validated 1D-A
  // hard-window weight with kappa->a2). Matter move: the validated local geodesic matter_local_B(a2,B0,hwB)
  // (links fixed => A invariant). RM pins <A>=A0 AND <B>=B0 jointly => a1=-dlnrho/dA, a2=-(1/2)dlnrho/dB.
  // Reuses gauge_sweep_llrB's dB bracket + matter_local_B verbatim; only the joint window/weight is new.
  double gauge_sweep_2d(Real a1, Real a2, Real A0, Real hwA, Real B0, Real hwB, bool driveIn,
                        std::uint64_t sweepid) {
    long acc = 0, tot = 0;
    const Real Alo = A0 - hwA, Ahi = A0 + hwA, Blo = B0 - hwB, Bhi = B0 + hwB;
    for (std::int64_t s = 0; s < hmc.lat.vol; ++s)
      for (int mu = 0; mu < D; ++mu) {
        const Cmat<N> Sig = staple<D, N>(hmc.U, s, mu);
        const std::int64_t y = hmc.lat.neighbor_fwd(s, mu);
        const DVec px = hmc.phi.get(s), py = hmc.phi.get(y);
        for (int hh = 0; hh < hb_nhit; ++hh) {
          AlgVec<N> g{};
          for (int a = 0; a < n_gen<N>(); ++a)
            g[a] = hb_width * hmc.rng.gauss(Rng::key(0xB2D7, sweepid, s, mu,
                                                     static_cast<std::uint64_t>(a) * 64 + hh));
          const Cmat<N> Uo = hmc.U(s, mu);
          const Cmat<N> Up = expi<N>(alg_to_mat<N>(g)) * Uo;
          Cmat<N> dU = Up; dU -= Uo;
          const Real dA = -(1.0 / N) * reTrProd(dU, Sig);                       // gauge action change (beta=1)
          const Real dB = dot(px, hmc.rep->rotate(Up, py)).real()               // matter bond change
                        - dot(px, hmc.rep->rotate(Uo, py)).real();
          const Real An = A_run + dA, Bn = B_run + dB;
          const bool Abox = (An >= Alo && An <= Ahi), Bbox = (Bn >= Blo && Bn <= Bhi);
          const double r = hmc.rng.uniform(Rng::key(0xB2D8, sweepid, s, mu, hh));
          bool accept;
          const bool now_box = (A_run >= Alo && A_run <= Ahi) && (B_run >= Blo && B_run <= Bhi);
          if (driveIn && !now_box) {                                            // seed: greedy pull to (A0,B0)
            accept = (std::hypot((An - A0) / hwA, (Bn - B0) / hwB)
                      < std::hypot((A_run - A0) / hwA, (B_run - B0) / hwB));
          } else if (Abox && Bbox) {                                           // joint hard window + tilt
            const Real dS = a1 * dA - 2.0 * a2 * dB;
            accept = (dS <= 0.0 || r < std::exp(-dS));
          } else {
            accept = false;                                                     // leaves either box -> reject
          }
          if (accept) { hmc.U(s, mu) = Up; A_run = An; B_run = Bn; ++acc; }
          ++tot;
        }
      }
    return tot ? double(acc) / double(tot) : 0.0;
  }

  // One 2D trajectory: a joint-windowed gauge sweep + n_mloc local matter sweeps (matter leaves A invariant).
  void heatbath_traj_2d(Real a1, Real a2, Real A0, Real hwA, Real B0, Real hwB) {
    gauge_sweep_2d(a1, a2, A0, hwA, B0, hwB, /*driveIn=*/false, gctr++);
    double al = 0.0;
    for (int i = 0; i < n_mloc; ++i) al += matter_local_B(a2, B0, hwB, sctr++);
    al /= std::max(1, n_mloc);
    if (mb_adapt) {
      mb_step *= std::exp(0.10 * (al - 0.5));
      if (mb_step < 1e-3) mb_step = 1e-3;
      if (mb_step > 1.5) mb_step = 1.5;
    }
    mloc_asum += al; ++mloc_an;
    if (al > 0.5) ++traj_acc;
    ++traj_tot;
  }

  // Seed a 2D cell: drive (A,B) into the joint box (matter HMC at eff-kappa a2 + greedy gauge), then settle.
  void seed_2d(Real a1, Real a2, Real A0, Real hwA, Real B0, Real hwB, int nseed) {
    A_run = A(); B_run = B_extensive();
    for (int i = 0; i < 400 && (std::abs(A_run - A0) > hwA || std::abs(B_run - B0) > hwB); ++i) {
      scalar_hmc(a2);                                                  // equilibrate matter at eff-kappa a2
      A_run = A(); B_run = B_extensive();
      gauge_sweep_2d(a1, a2, A0, hwA, B0, hwB, /*driveIn=*/true, gctr++);
    }
    for (int i = 0; i < nseed; ++i) heatbath_traj_2d(a1, a2, A0, hwA, B0, hwB);
    hmc.U.reunitarize_all(); A_run = A(); B_run = B_extensive();
  }

  // 2D RM: jointly pin <A>=A0 (tune a1, like beta) and <B>=B0 (tune a2, like kappa; sign-flipped). Returns
  // the tail-averaged a1; a2 via a2_out. Diagnostics: gauge+matter acceptance, per-axis residuals, means.
  Real rm_solve_2d(Real A0, Real hwA, Real B0, Real hwB, Real a1_0, Real a2_0, int Kmax, int NRM, int Kfloor,
                   bool adaptive, Real* a2_out, double* accM, double* residA, double* residB,
                   double* meanA_out, double* meanB_out, int* Kused_out) {
    const Real WA = 2.0 * hwA, WB = 2.0 * hwB;
    const Real gA0 = 12.0 / (WA * WA), gB0 = 12.0 / (WB * WB);
    const int n_find = std::max(1, NRM / 2);
    Real a1 = a1_0, a2 = a2_0;
    Real srA = 0, srB = 0, sA = 0, sB = 0, a1s = 0, a2s = 0; int nt = 0, ns = 0;
    mloc_asum = 0.0; mloc_an = 0;
    int K_use = Kmax;
    std::vector<Real> Abuf;
    for (int m = 0; m < NRM; ++m) {
      mb_adapt = (m < n_find);
      Real sumA = 0, sumB = 0;
      for (int k = 0; k < K_use; ++k) {
        heatbath_traj_2d(a1, a2, A0, hwA, B0, hwB);
        sumA += A_run; sumB += B_run;
        if (adaptive && m < n_find) Abuf.push_back(A_run);
      }
      hmc.U.reunitarize_all(); A_run = A(); B_run = B_extensive();    // resync both trackers per RM iter
      const Real meanA = sumA / K_use, meanB = sumB / K_use;
      const Real gA = (m < n_find) ? gA0 / std::sqrt(Real(m + 1)) : gA0 / Real(m - n_find + 1);
      const Real gB = (m < n_find) ? gB0 / std::sqrt(Real(m + 1)) : gB0 / Real(m - n_find + 1);
      a1 += gA * (meanA - A0);                                        // A-axis: raise a1 -> lower <A> (beta)
      a2 += -gB * (meanB - B0);                                       // B-axis: raise a2 -> raise <B> (flip)
      if (adaptive && m + 1 == n_find) { const Real tau = tau_int(Abuf);
        K_use = std::max(Kfloor, std::min(Kmax, static_cast<int>(std::ceil(kSokalC * tau)))); }
      if (m >= n_find) { a1s += a1; a2s += a2; ++ns;
        srA += (meanA - A0) * (meanA - A0); srB += (meanB - B0) * (meanB - B0);
        sA += meanA; sB += meanB; ++nt; }
    }
    if (a2_out)    *a2_out    = ns ? a2s / ns : a2;
    if (accM)      *accM      = mloc_an ? mloc_asum / static_cast<double>(mloc_an) : 0.0;
    if (residA)    *residA    = nt ? std::sqrt(srA / nt) : 0.0;
    if (residB)    *residB    = nt ? std::sqrt(srB / nt) : 0.0;
    if (meanA_out) *meanA_out = nt ? sA / nt : A();
    if (meanB_out) *meanB_out = nt ? sB / nt : B_extensive();
    if (Kused_out) *Kused_out = K_use;
    return ns ? a1s / ns : a1;
  }
};

}  // namespace gh
