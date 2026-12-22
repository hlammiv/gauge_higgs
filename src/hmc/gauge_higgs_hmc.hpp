#pragma once
// Combined gauge + Higgs HMC for an arbitrary irrep R. Reuses the symplectic
// integrator structure of the pure-gauge engine; the kick now updates BOTH the
// link momentum (gauge force + matter back-reaction) and the scalar momentum.
// Nested multiple-timescale (gauge fine / Higgs coarse) is a planned extension;
// this is single-timescale leapfrog / Omelyan 2MN. See theory_notes §2, §4.
#include "action/gauge_wilson.hpp"
#include "action/scalar_higgs.hpp"
#include "hmc/hmc.hpp"  // for Integrator enum
#include "core/profile.hpp"  // GH_PROF_* (no-op unless -DGH_PROFILE)
#include "u1/u1_mucab.hpp"   // struct MucaB (generic Wang-Landau bias g(B); reused for SU(2) muca-in-L_link)
#include <cmath>

namespace gh {

template <int D, int N>
struct GaugeHiggsHMC {
  Lattice<D>       lat;
  GaugeField<D, N> U;
  LinkMom<D, N>    P, Flink;      // link momentum + reusable link-force buffer
  CVecField<D>     phi, pi, Fphi; // scalar field, momentum, reusable scalar-force buffer
  const Representation<N>* rep = nullptr;
  Rng rng;
  // couplings
  Real beta = 2.3, kappa = 0.1, lambda = 0.5, tau = 1.0;
  // Optional pluggable on-site potential (e.g. the multi-invariant potential that locks
  // a discrete subgroup H). If null, the simple lambda(phi^dag phi-1)^2 quartic is used.
  const OnsitePotential<N>* potential = nullptr;
  int  nmd = 20;
  Integrator integ = Integrator::Omelyan2MN;
  bool reunit_each_traj = true;
  // Per-kick D^(R)(U_link) cache [layout s*D+mu]. Within one kick U is fixed, so each link's
  // rep matrix is built ONCE here and reused across rotate/rotate_dag/hop_link_g in both the
  // scalar force and the matter back-reaction (GeneralRep otherwise recomputes fast_D ~3x per
  // link). Pure memoization -> bit-identical HMC. Only enabled for link_cacheable() reps
  // (e.g. the GeneralRep fast path); others keep the per-call path unchanged.
  std::vector<DMat> Dcache;
  bool use_link_cache = false;
  bool frozen_phi = false;   // |phi_x|=1 frozen-length (sphere) scalar HMC: geodesic drift +
                             // tangent-projected momentum, removing the radial |phi| mode so
                             // kappa probes the gauge-Higgs transition, not radial condensation.
  // stats
  std::uint64_t traj_count = 0, accept_count = 0;
  Real last_dH = 0.0;

  // ---- multicanonical-in-matter (Wang-Landau bias g(B) on the extensive hopping B = matter_B) ----
  // Ported from the U(1) MucaB to TUNNEL the joint gauge+matter first-order jump: biasing the matter order
  // parameter B flattens its barrier and the gauge co-relaxes via the HMC. STABLE WL convention: biased
  // weight exp(-S - g(B)) with wl_record g+=f at the VISITED bin (over-visited bins gain g -> exp(-g)
  // suppresses them -> the chain flees -> the histogram flattens). With S = beta*A - kappa*B + V the
  // effective matter action is V - kappa*B + g(B)  =>  matter force uses kappa_eff = kappa - g'(B); HMC
  // accept ADDS dg = g(B_f) - g(B_i) to dH. (The opposite sign exp(-S+g)/kappa+g' is POSITIVE feedback and
  // traps the chain -- do not use it.) EVERYTHING is gated on (mucab != nullptr): with no muca, keff()==kappa
  // and the accept correction is skipped, so the gh_string / non-muca path is BYTE-IDENTICAL.
  u1::MucaB* mucab = nullptr;   // Wang-Landau bias (non-null => muca active)
  bool   muca_build = false;    // (unused here; WL recording done by the driver per outer iteration)
  double B_run = 0.0;           // running B for the broad matter Metropolis (resynced each sweep)

  // ---- multicanonical-in-GAUGE-ACTION (Wang-Landau bias g(A) on the extensive plaquette action A) ----
  // A-axis analog of mucab, to TUNNEL the first-order GAUGE-freezing (confined<->frozen) jump where the
  // matter CO-JUMPS (biasing B alone can't drag the gauge across; biasing A flattens the gauge barrier and
  // the matter co-relaxes via the broad matter move). SAME STABLE convention as mucab: biased weight
  // exp(-S - g(A)), S = beta*A - kappa*B + V, WL wl_record g+=f at the visited A-bin (over-visited A gains g
  // -> exp(-g) suppresses -> the chain flees -> the A-histogram flattens). The effective GAUGE action is
  // beta*A + g(A)  =>  the gauge force uses beta_eff = beta + g'(A) (add_gauge_force is linear in its beta
  // argument, so this is exact); the HMC accept ADDS dg = g(A_f) - g(A_i) to dH. EVERYTHING is gated on
  // (mucaA != nullptr): with no A-bias beta_eff_A()==beta and the accept correction is skipped, so the
  // non-muca / mucab-only path is BYTE-IDENTICAL. Reweight: canonical P(A) = biased-visit * exp(+g(A)).
  u1::MucaB* mucaA = nullptr;   // Wang-Landau bias g(A) on the extensive gauge action (non-null => active)

  Real matter_B_now() const { return matter_B<D, N>(phi, U, *rep); }
  // kappa_eff = kappa - g'(B): the bias slope at the current B. Recomputes B (O(vol*D*d^2)); fine at L<=6.
  Real keff() const { return mucab ? kappa - Real(mucab->gprime(double(matter_B_now()))) : kappa; }
  // Extensive gauge (plaquette) action A = gauge_action(U, beta=1) = sum_pl (1-(1/N)ReTrU_pl); conjugate to beta.
  Real gauge_A_now() const { return gauge_action<D, N>(U, 1.0); }
  // beta_eff = beta + g'(A): the A-bias slope at the current A. == beta when mucaA==null. Recomputes A (O(vol*D)).
  Real beta_eff_A() const { return mucaA ? beta + Real(mucaA->gprime(double(gauge_A_now()))) : beta; }

  GaugeHiggsHMC(const std::array<int, D>& extents, const Representation<N>& R, std::uint64_t seed)
      : lat(extents), U(lat), P(lat), Flink(lat),
        phi(lat, R.d), pi(lat, R.d), Fphi(lat, R.d), rep(&R), rng(seed) {
    use_link_cache = R.link_cacheable();
    if (use_link_cache) Dcache.resize(static_cast<std::size_t>(lat.vol) * D);
  }

  // Rebuild the per-link D^(R)(U) cache for the CURRENT U (call once at the start of each kick).
  void build_Dcache() {
    GH_PROF_SCOPE(build_Dcache);
    #pragma omp parallel for schedule(static)
    for (std::int64_t s = 0; s < lat.vol; ++s)
      for (int mu = 0; mu < D; ++mu)
        Dcache[static_cast<std::size_t>(s) * D + mu] = rep->cache_rep_matrix(U(s, mu));
  }

  // ---- frozen-length |phi_x|=1 helpers (per-site sphere; real rep -> S^{d-1}, complex -> S^{2d-1}) ----
  // Project pi onto the tangent space at phi (remove the radial part Re(phi^dag pi) phi), per site.
  void project_pi_tangent() {
    const int d = phi.d;
    #pragma omp parallel for schedule(static)
    for (std::int64_t s = 0; s < lat.vol; ++s) {
      const std::size_t o = static_cast<std::size_t>(s) * d;
      Real rp = 0.0;
      for (int k = 0; k < d; ++k) rp += (std::conj(phi.data[o + k]) * pi.data[o + k]).real();
      for (int k = 0; k < d; ++k) pi.data[o + k] -= Complex(rp, 0.0) * phi.data[o + k];
    }
  }
  // Normalize each site to |phi_x|=1 (call once at init for a frozen-length run).
  void normalize_phi() {
    const int d = phi.d;
    #pragma omp parallel for schedule(static)
    for (std::int64_t s = 0; s < lat.vol; ++s) {
      const std::size_t o = static_cast<std::size_t>(s) * d;
      Real n2 = 0.0; for (int k = 0; k < d; ++k) n2 += std::norm(phi.data[o + k]);
      if (n2 > 0.0) { const Real inv = 1.0 / std::sqrt(n2);
        for (int k = 0; k < d; ++k) phi.data[o + k] *= Complex(inv, 0.0); }
    }
  }
  // Exact great-circle (geodesic) drift of (phi,pi) on the unit sphere by time eps, per site:
  //   phi' = cos(r eps) phi + sin(r eps) pi/r ,  pi' = -r sin(r eps) phi + cos(r eps) pi ,  r=|pi|.
  // This is the exact constrained free flow: keeps |phi|=1 and pi tangent to machine precision,
  // and is time-reversible -> a valid symplectic scalar drift for the frozen-length HMC.
  void geodesic_drift(Real eps) {
    const int d = phi.d;
    #pragma omp parallel for schedule(static)
    for (std::int64_t s = 0; s < lat.vol; ++s) {
      const std::size_t o = static_cast<std::size_t>(s) * d;
      Real r2 = 0.0; for (int k = 0; k < d; ++k) r2 += std::norm(pi.data[o + k]);
      const Real r = std::sqrt(r2);
      if (r < 1e-300) continue;
      const Real c = std::cos(r * eps), sn = std::sin(r * eps);
      for (int k = 0; k < d; ++k) {
        const Complex f = phi.data[o + k], p = pi.data[o + k];
        phi.data[o + k] = Complex(c, 0.0) * f + Complex(sn / r, 0.0) * p;
        pi.data[o + k]  = Complex(-r * sn, 0.0) * f + Complex(c, 0.0) * p;
      }
    }
  }

  // Broad-proposal sphere Metropolis on the matter field -- the multicanonical TUNNELING move. The small
  // geodesic HMC step cannot drive B across the first-order jump; this proposes a FRESH unit vector per site
  // (broad) and accepts under the biased matter weight:  d(-S-g) = -dV + kappa*dB - [g(B+dB)-g(B)].
  // Only the matter sector (onsite V + the 2D bonds touching the site) and B change; the gauge is untouched.
  // Maintains B_run (resynced from matter_B at sweep start; per-move dB is exact). |phi|=1 preserved by the
  // unit-normalized proposal. With mucab==null the g-terms drop -> a valid (unbiased) broad matter update.
  // w = proposal width: phi_new = normalize(phi_old + w * xi), xi ~ complex Gaussian. w -> inf is a fully
  // random direction (rejected for a strong potential); small w is local. Tune w for ~30-50% acceptance.
  double broad_metro_sweep(std::uint64_t sweepid, Real w = 0.4) {
    const int d = phi.d;
    B_run = double(matter_B_now());
    std::uint64_t acc = 0, tot = 0;
    for (std::int64_t s = 0; s < lat.vol; ++s) {
      const DVec pold = phi.get(s);
      DVec pnew = pold;
      Real n2 = 0.0;
      for (int k = 0; k < d; ++k) {
        const Real re = rng.gauss(Rng::key(0xB1A, sweepid, static_cast<std::uint64_t>(s), static_cast<std::uint64_t>(2 * k)));
        const Real im = rng.gauss(Rng::key(0xB1A, sweepid, static_cast<std::uint64_t>(s), static_cast<std::uint64_t>(2 * k + 1)));
        pnew(k) = pold(k) + Complex(w * re, w * im);
        n2 += std::norm(pnew(k));
      }
      const Real inv = 1.0 / std::sqrt(n2);
      for (int k = 0; k < d; ++k) pnew(k) *= Complex(inv, 0.0);
      const Real dV = potential ? (potential->value(pnew) - potential->value(pold)) : Real(0);
      Real dB = 0.0;                                   // bonds touching s: forward s->s+mu, backward s-mu->s
      for (int mu = 0; mu < D; ++mu) {
        const DVec Dfy = rep->rotate(U(s, mu), phi.get(lat.neighbor_fwd(s, mu)));        // phi_s = 1st factor
        dB += 2.0 * (dot(pnew, Dfy).real() - dot(pold, Dfy).real());
        const std::int64_t sb = lat.neighbor_bwd(s, mu);
        const DVec px_b = phi.get(sb);                                                  // phi_s = 2nd factor
        dB += 2.0 * (dot(px_b, rep->rotate(U(sb, mu), pnew)).real()
                   - dot(px_b, rep->rotate(U(sb, mu), pold)).real());
      }
      Real dlog = -dV + kappa * dB;
      if (mucab) dlog -= mucab->gval(B_run + dB) - mucab->gval(B_run);
      const double rr = rng.uniform(Rng::key(0xB2A, sweepid, static_cast<std::uint64_t>(s), 0));
      if (dlog >= 0.0 || rr < std::exp(dlog)) { phi.set(s, pnew); B_run += dB; ++acc; }
      ++tot;
    }
    return tot ? double(acc) / double(tot) : 0.0;
  }

  Real hamiltonian() const {
    return P.kinetic() + pi.kinetic()
         + gauge_action<D, N>(U, beta)
         + (potential ? scalar_action<D, N>(phi, U, *rep, kappa, *potential)
                      : scalar_action<D, N>(phi, U, *rep, kappa, lambda));
  }

  void kick(Real eps) {
    GH_PROF_SCOPE(kick);
    // U is fixed across this kick: build each link's D^(R)(U) once and reuse it across the
    // matter back-reaction and the scalar force (kills GeneralRep's ~3x fast_D recompute).
    if (use_link_cache) build_Dcache();
    const std::vector<DMat>* dc = use_link_cache ? &Dcache : nullptr;
    const Real ke = keff();   // kappa - g'(B) under the multicanonical bias; == kappa when mucab==null
    // link force: gauge staple + matter staple ; P -= eps F
    Flink.zero();
    { GH_PROF_SCOPE(add_gauge_force);
      add_gauge_force<D, N>(U, beta_eff_A(), Flink); }   // muca-in-A: beta_eff = beta + g'(A) (== beta if mucaA null)
    { GH_PROF_SCOPE(add_matter_link_force);
      add_matter_link_force<D, N>(phi, U, *rep, ke, Flink, dc); }
    #pragma omp parallel for schedule(static)
    for (std::int64_t i = 0; i < static_cast<std::int64_t>(P.p.size()); ++i)
      for (int a = 0; a < n_gen<N>(); ++a) P.p[i][a] -= eps * Flink.p[i][a];
    // scalar force ; pi += eps F_phi
    { GH_PROF_SCOPE(scalar_force);
    if (potential) scalar_force<D, N>(phi, U, *rep, ke, *potential, Fphi, dc);
    else           scalar_force<D, N>(phi, U, *rep, ke, lambda, Fphi, dc); }
    #pragma omp parallel for schedule(static)
    for (std::size_t i = 0; i < pi.data.size(); ++i) pi.data[i] += eps * Fphi.data[i];
    if (frozen_phi) project_pi_tangent();   // drop the radial force component (|phi|=1 constraint)
  }

  void drift(Real eps) {
    #pragma omp parallel for schedule(static)
    for (std::int64_t s = 0; s < lat.vol; ++s)
      for (int mu = 0; mu < D; ++mu) {
        Cmat<N> Pm = alg_to_mat<N>(P(s, mu));
        Pm *= Complex(eps, 0.0);
        U(s, mu) = expi<N>(Pm) * U(s, mu);
      }
    if (frozen_phi) { geodesic_drift(eps); return; }   // |phi|=1: great-circle drift on the sphere
    #pragma omp parallel for schedule(static)
    for (std::size_t i = 0; i < phi.data.size(); ++i) phi.data[i] += eps * pi.data[i];
  }

  void md_evolve() {
    const Real eps = tau / nmd;
    if (integ == Integrator::Leapfrog) {
      kick(0.5 * eps);
      for (int i = 0; i < nmd; ++i) { drift(eps); if (i != nmd - 1) kick(eps); }
      kick(0.5 * eps);
    } else {
      const Real lam = kOmelyanLambda;
      kick(lam * eps);
      for (int i = 0; i < nmd; ++i) {
        drift(0.5 * eps);
        kick((1.0 - 2.0 * lam) * eps);
        drift(0.5 * eps);
        kick((i != nmd - 1 ? 2.0 * lam : lam) * eps);
      }
    }
  }

  void refresh_momenta() {
    const std::uint64_t sg = Rng::key(0xC3, traj_count);
    const std::uint64_t ss = Rng::key(0xD4, traj_count);
    P.refresh(rng, sg);
    pi.gaussian(rng, ss, rep->real);
    if (frozen_phi) project_pi_tangent();   // Gaussian momentum restricted to the tangent space
  }

  bool trajectory() {
    refresh_momenta();
    std::vector<Cmat<N>> U_save  = U.u;
    std::vector<Complex> phi_save = phi.data;

    const Real H_i = hamiltonian();
    const double Bi = mucab ? double(matter_B_now()) : 0.0;   // pre-MD B for the muca-in-B accept correction
    const double Ai = mucaA ? double(gauge_A_now())  : 0.0;   // pre-MD A for the muca-in-A accept correction
    md_evolve();
    if (reunit_each_traj) U.reunitarize_all();
    const Real H_f = hamiltonian();

    last_dH = H_f - H_i;
    // multicanonical: integrate the BIASED Hamiltonian (force via kappa_eff) but accept on the EXACT
    // biased dH = dH_unbiased + dg, dg = g(B_f) - g(B_i). The +dg accept correction is MANDATORY for a
    // correct biased ensemble (piecewise-linear g is non-conservative in the MD; the exact gval diff fixes it).
    if (mucab) last_dH += Real(mucab->gval(double(matter_B_now())) - mucab->gval(Bi));
    if (mucaA) {
      const double Af = double(gauge_A_now());
      if (Af < mucaA->Bmin || Af > mucaA->Bmax) last_dH = Real(1e300);            // HARD window wall (g=+inf outside)
      else last_dH += Real(mucaA->gval(Af) - mucaA->gval(Ai));                    // muca-in-A accept correction
    }
    ++traj_count;
    const double r = rng.uniform(Rng::key(0xE5, traj_count));
    bool accept = (last_dH <= 0.0) || (r < std::exp(-last_dH));
    if (accept) ++accept_count;
    else { U.u = U_save; phi.data = phi_save; }
    return accept;
  }

  double acceptance() const { return traj_count ? double(accept_count) / double(traj_count) : 0.0; }
};

}  // namespace gh
