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

  explicit LLRWindow(GaugeHiggsHMC<D, N>& h) : hmc(h) {}

  // Extensive bistable gauge energy (conjugate to beta).
  Real A() const { return gauge_action<D, N>(hmc.U, 1.0); }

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
  void seed(Real a1, Real A0, Real lw, Real hw, Real kappa, int nseed) {
    hmc.kappa = kappa;
    if (use_heatbath) {
      A_run = A();                                                 // resync incremental tracker at cell start
      if (hard_window)                                            // pull A into [A0-hw,A0+hw] first (greedy)
        for (int i = 0; i < 300 && std::abs(A_run - A0) > hw; ++i)
          gauge_sweep_llr(a1, A0, lw, hw, /*driveIn=*/true, gctr++);
      for (int i = 0; i < nseed; ++i) heatbath_traj(a1, A0, lw, hw, kappa);
      hmc.U.reunitarize_all(); A_run = A();                        // kill accumulated drift
    } else {
      for (int i = 0; i < nseed; ++i) restrained_traj(a1, A0, lw);
    }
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
                int* Kused_out = nullptr) {
    hmc.kappa = kappa;
    const Real W = 2.0 * hw;
    const Real g0 = 12.0 / (W * W);                               // window-variance slope normalization
    const int n_find = std::max(1, NRM / 2);                      // FIND phase length (then AVERAGE)
    Real a1 = a1_0;
    Real sumr = 0, sumA = 0, a1sum = 0; int nt = 0, a1n = 0;
    const long t0 = traj_tot, a0 = traj_acc;
    int K_use = Kmax;
    std::vector<Real> Abuf;                                        // FIND-phase A-series (converged-a1 tau)
    for (int m = 0; m < NRM; ++m) {
      Real s = 0;
      for (int k = 0; k < K_use; ++k) {
        Real Ak;
        if (use_heatbath) { heatbath_traj(a1, A0, lw, hw, kappa); Ak = A_run; }
        else              { restrained_traj(a1, A0, lw);         Ak = A(); }
        s += Ak; if (adaptive && m < n_find) Abuf.push_back(Ak);
      }
      if (use_heatbath) { hmc.U.reunitarize_all(); A_run = A(); }   // resync per RM iter (kills drift)
      const Real meanA = s / K_use;
      const Real g = (m < n_find) ? g0 / std::sqrt(static_cast<Real>(m + 1))   // FIND: slow sqrt decay
                                  : g0 / static_cast<Real>(m - n_find + 1);    // AVERAGE: fresh 1/m' clock
      a1 += g * (meanA - A0);
      if (adaptive && m + 1 == n_find) {                          // adapt K at the CONVERGED a1 (on-branch tau)
        const Real tau = tau_int(Abuf);
        K_use = std::max(Kfloor, std::min(Kmax, static_cast<int>(std::ceil(kSokalC * tau))));
      }
      if (m >= n_find) { a1sum += a1; ++a1n; }                    // Polyak-Ruppert tail-average of a1
      if (m >= n_find) { sumr += (meanA - A0) * (meanA - A0); sumA += meanA; ++nt; }
    }
    if (acc_hmc) { const long dt = traj_tot - t0, da = traj_acc - a0; *acc_hmc = dt ? double(da) / double(dt) : 0.0; }
    if (resid)    *resid    = nt ? std::sqrt(sumr / nt) : 0.0;
    if (meanA_out) *meanA_out = nt ? sumA / nt : A();
    if (Kused_out) *Kused_out = K_use;
    return a1n ? a1sum / a1n : a1;                                 // tail-averaged a1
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
    if (scalar_hmc(kappa)) ++traj_acc;
    ++traj_tot;
  }
};

}  // namespace gh
