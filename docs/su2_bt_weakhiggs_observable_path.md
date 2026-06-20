# SU(2) -> 2T: THE PATH to the weak-coupling <-> Higgs boundary

Decision doc. Synthesizes (a) the just-disproven spin-3 Wilson-loop screening probe, (b) the
candidate replacement m_V (gh_vecmass, the Sigma_a n^a F^a gauge-boson mass), and (c) the full U(1)
m_gamma resolution saga, into a single staged, workstation-sized recommended path.

Date: 2026-06-20. Branch context: llr-density-of-states.

---

## TL;DR VERDICT

**Will m_V locate the weak<->Higgs boundary? MARGINAL — and it is the WRONG lead observable.**

The weak<->Higgs separation is NOT a massless-vs-massive contrast (which m_V is built to detect). It is
the **1st-order gauge FREEZING line beta_f(kappa) where it exists, and a CROSSOVER where it does not**
(low kappa, past the triple point kappa* ~ 3.5). Both phases are center-deconfined AND, by
Fradkin-Shenker, both are MASSIVE (2T is a discrete nonabelian little group with no continuous residual,
so there is no genuine massless photon in either phase). m_V can therefore at best read massive/massive;
any apparent light-vs-heavy contrast is resolution-limited, estimator-fragile, and equilibration-trapped
in exactly the ways the U(1) m_gamma saga documents — and worst of all it risks MANUFACTURING a phantom
massless "Coulomb" corner that FS forbids.

**The repo already filed the Tr(Phi F) / m_V operator as "NEGATIVE CONTROL ONLY, NOT a discriminator"**
and explicitly BANS the inference "all bosons massive => discrete"
(memory su2-discrete-BTBOBI-campaign-plan, lines 19-21; verified 2026-06-20).

**THE PATH (cheapest decisive, no new code, mostly local):**
1. **GH_COLD-vs-hot HYSTERESIS** loop at fixed kappa, scanning beta, L=8 (gh_string, hours, local).
   A coexistence gap plaq_cold - plaq_hot that OPENS pins beta_f (kappa>=4: gap 0.07->0.37); a gap that
   closes continuously confirms the FS crossover (kappa below triple ~3.5) and there is NO boundary to find.
2. **Small-L LLR equal-weight beta_f** (L4 clean, +L6, FSS in L) on this branch to QUOTE beta_f.
   NOT canonical L=8/16 (won't tunnel the barrier); NOT L=8 LLR (RM saturation).
3. **chi_link FSS** at low kappa to certify the crossover (no volume growth => continuously connected).
4. m_V is run, if at all, ONLY as the deep-Higgs analytic NEGATIVE CONTROL (gate, not locator), and only
   after fixing the hot-start in gh_vecmass.cpp:126.

---

## 1. Why the spin-3 Wilson-loop screening probe failed (settled)

spin-3 ({6}, d=7) is the only screened rep for 2T (center-blind, Z2 survives so the fundamental loop is
unscreenable; spin-3 is the lowest 2T-singlet-carrying rep). The screening probe is RIGHT IN PRINCIPLE.
But spin-3 has Casimir C2 = 12 (~16x fundamental), so W_rep(R) ~ exp(-C2 * self-energy * perimeter) is
swamped by perimeter self-energy: V(R) reads FLAT everywhere (self-energy dominated, signal below noise
for R>=2) and the Creutz ratio comes out NEGATIVE (unphysical). The probe is UNMEASURABLE as a Wilson
loop. This is a signal-to-noise wall in the heavy rep, not a physics error.

(Note: this is the screening of the CENTER-DECONFINEMENT axis. It does not, and was never going to,
separate weak from Higgs — both are center-deconfined. The screening probe was aimed at the wrong axis.)

---

## 2. The U(1) m_gamma saga and what transfers (verified against code)

The BT m_V code REUSES the U(1) machinery VERBATIM. Confirmed by direct read:
- gaugeboson_correlator.hpp:44 `#include "u1/photon_structure.hpp"` then re-exports `photon_momenta`
  and `photon_mass_fit` "VERBATIM ... pure post-processing on per-config scalar arrays" (header lines 41-44).
- The operator O_{0i} = n^a F^a_{0i} (gaugeboson_op.hpp:5-9, 94-98) is a field-strength CURL, structurally
  identical to U(1)'s reduce_angle(theta_munu) (correlator header lines 6-14). So
  <S(p)> ~ phat2 * Z / (phat2 + m^2) and the SF channel inherits EVERY U(1) resolution pathology.
- gh_vecmass.cpp:126 hardcodes `hmc.U.hot(hmc.rng, 0.8)` — the EXACT mode_pm hot-start bug from
  u1-frozen-mgamma-hotstart-nonequilibration.

### Issues that TRANSFER to BT m_V (because code + operator are identical curls):
- **(T1) The L_s resolution wall.** phat2_min = (2 sin(pi/L_s))^2: L_s=8 -> 0.586 (fatal), L_s=16 -> 0.152,
  L_s=20 -> 0.098, L_s=24 -> 0.068. If m_V is read off the structure factor, L=8 is too coarse and MORE
  CONFIGS WILL NOT FIX IT (U(1): more stats made L=8 WORSE). Cure is GEOMETRIC anisotropy (large L_s ~20-24,
  modest L_t ~8), NOT 16^4, NOT spacing anisotropy.
- **(T2) The a + b*phat2 SF degeneracy / false-tiny-error negative-m^2.** Same linfit (photon_mass_fit),
  same fragility at marginal resolution. Use the model-free R-ratio R(pmin)/R(2nd) (~2 massless, ~1 massive),
  not the m^2 fit, as the primary read.
- **(T3) The false-massless FLOOR at weak coupling.** Transfers AND is WORSE for BT: the weak-coupling side
  has a LIGHT (not massless) m_V; when its true mass sits below the L_s floor it reads false-massless,
  MANUFACTURING a fake "Coulomb" where FS says there is none.
- **(T4) Hot-start non-equilibration (the most dangerous).** In U(1), tau_int of the ordering zero-mode
  exploded ~80x and a hot start FAKED a massless photon deep in the ordered/Higgs phase (acceptance looked
  healthy = relaxation, not rejection). For BT the freezing line is 1st-order with tau_int=27 at the
  chi_plaq spike (BTBOBI:69) and UNtunnelable by HMC; gh_vecmass.cpp:126 hard-codes hot(0.8). A hot start
  deep in the frozen phase will under-equilibrate and could FAKE a light/massless vector. MUST replace with
  GH_COLD/annealed + therm >= 10*tau + a hot-vs-cold agreement certificate.
- **(T5) Near-conserved-flux sum rule on the timeslice tail.** O is still a curl, so the plateau channel
  likely inherits a near-sum-rule on the connected long-t tail (gh_vecmass.cpp:165 already notes the tail
  "dives through the cosh minimum at Lt/2 and is pure noise"). The plateau is trustworthy only in a short
  high-SNR window [1, Lt/4] AND only when m_V is genuinely HEAVY (deep Higgs) = the negative-control regime.

### Issues that DO NOT transfer:
- **(N1) The SF degeneracy being CURABLE by larger L_s.** In U(1) the both-charges-screened degeneracy was
  cured by L_s=20/24 because one phase was TRULY massless (a diverging pole). For BT both phases are massive,
  so NO L_s cures the both-massive near-degeneracy — it is PHYSICAL, not a resolution artifact. This is the
  crux: throwing resolution at m_V cannot create a contrast that does not exist.
- **(N2) The chi_plaq high-q mislabel.** That was a U(1)-analyzer-specific failure (_significant() deleting
  the pure-gauge line). For BT, chi_plaq IS the correct freezing locator (1st-order spike 132/47/21 at
  k4/6/8), not a confound.
- **(N3) The "intermediate Coulomb wedge / threshold at q=5" topology.** That is a charge-screening
  phenomenon of compact U(1)+charge-q. 2T has no such wedge; the analogue (weak-coupling corner) is
  bounded by only 2 lines and is FS-connected to Higgs.

---

## 3. Is weak <-> Higgs even SHARP?

**Not uniformly. It is two different objects depending on kappa:**
- **kappa >= ~4: a genuine 1st-order FREEZING transition** (sharp). chi_plaq spike 132/47/21 at k4/6/8,
  hysteresis gap widening 0.07->0.37, tau_int=27. This IS a boundary to locate -> beta_f(kappa).
- **kappa below the triple point kappa* ~ 3.5: a CROSSOVER** (not sharp). FS predicts weak-coupling and
  Higgs are ANALYTICALLY CONNECTED. There is NO boundary to find; chi_link FSS should show NO volume growth.

This changes what observable is needed: a SHARP first-order line is found by hysteresis / equal-weight LLR
(thermodynamic, latent heat), NOT by a mass measurement. A CROSSOVER is CONFIRMED by FSS showing no
divergence, NOT located. In NEITHER regime is m_V the natural instrument: it is the right instrument only
for a continuous massless<->massive transition, which is exactly the case FS rules out here.

---

## 4. Does smearing rescue anything?

**No — not the spin-3 screening, and not in the way that matters for m_V.**
- Spin-3 Wilson loop: smearing (APE/HYP / static-potential UV-noise reduction) cuts the PERIMETER
  self-energy and improves ground-state overlap. But the spin-3 problem is a Casimir-amplified self-energy
  (~16x) crushing the SIGNAL exponent, plus the negative Creutz ratio = the loop has no positive area law to
  resolve at accessible R. Link smearing can rescue a marginal SNR; it cannot manufacture a measurable area
  term in a rep whose string would only be visible at R far beyond L_s/2. Smearing is a polish, not a rescue,
  for spin-3. (And it is aimed at the wrong axis anyway — center deconfinement, not weak-vs-Higgs.)
- m_V: smearing the gauge links does NOT change the L_s momentum floor (T1), does NOT remove the both-massive
  physical degeneracy (N1), and does NOT fix the hot-start trap (T4). It can mildly improve the SF SNR but
  the binding constraints are resolution/physics/equilibration, not UV noise. So smearing is NOT the lever.

Verdict on smearing: **NO for the spin-3 screening rescue; NO as the lever for m_V.** The static-potential
UV-noise fix is real but addresses a problem that is not the bottleneck here.

---

## 5. The bottleneck

**WRONG-OBSERVABLE**, not stats / resolution / smearing.

m_V is built to detect massless-vs-massive. BT has no massless phase (2T discrete, FS), so the contrast
m_V detects does not exist between weak and Higgs. Even granting a light-vs-heavy contrast, the U(1) saga
proves the read is resolution-limited (L_s wall), estimator-fragile (a+b*phat2 degeneracy), and
equilibration-trapped (hot-start fakes massless) — and the most dangerous of these (false-massless floor)
would manufacture a phantom Coulomb that FS forbids. The correct observable set is thermodynamic
(chi_plaq / hysteresis / LLR equal-weight beta_f) for the 1st-order freezing line, and FSS (chi_link) for
the crossover. Throwing resolution (L_s=24) or stats at m_V cannot create a boundary that is physically a
crossover, and cannot sharpen a 1st-order line that thermodynamics already pins for free.

---

## 6. RECOMMENDED PATH (staged, workstation-sized)

Order chosen so the cheapest, zero-new-code, decisive test runs first; m_V appears only as an optional gate.

**Stage 0 — HYSTERESIS bracket (local, hours, NO new code).**
gh_string + GH_COLD vs default hot, fixed kappa, scan beta on L=8. Deliverable: per-kappa coexistence gap
plaq_cold - plaq_hot. A gap that OPENS (kappa>=4) pins beta_f and proves 1st-order; a gap that closes
continuously confirms the FS crossover (kappa < ~3.5) — no boundary exists there. This is the single most
decisive, cheapest test and it reuses the BTBOBI-validated method. (Local 20c/8G handles a beta-scan per
kappa.)

**Stage 1 — QUOTE beta_f via small-L LLR + FSS (this branch; local L4, modest lenore L6).**
build/su2_llr, equal-weight beta_f at L=4 (clean back-bend, ~2 min/kappa) and L=6 (longer NRM~150), for
k4/5/6/8, then finite-size extrapolate to beta_f(inf). Cross-check vs L=8 chi_plaq-peak (k4~2.6, k6~2.3,
k8~2.6) + pure-2T 2.24 endpoint + the order map (crossover for kappa<=3). Trend k6: 1.91(L4) -> ~2.27(L6)
-> ~2.30(L8 chi-peak). DO NOT use L=8/16 LLR (RM saturation) or canonical L=8/16 (won't tunnel).
(memory su2-llr-betaf-branch-pinning, fixed at commits 00e1d4d + e90c174.)

**Stage 2 — CERTIFY the crossover at low kappa (FSS, cheap).**
chi_link FSS (L8 vs L12) at kappa below the triple point: FLAT / no volume growth => weak and Higgs
continuously connected, exactly as FS predicts. This closes the "is there a boundary at all" question on
the low-kappa side and prevents over-claiming a transition where there is none. (chi_link already emitted
by both drivers; only chi_plaq needed wiring and it is done.)

**Stage 3 (OPTIONAL) — m_V as the deep-Higgs NEGATIVE CONTROL (gate, not locator).**
ONLY if a referee demands the gauge-boson-mass cross-check. At a SINGLE deep-Higgs point, confirm
m_V^2 tracks the M_ab oracle (2/dim_G)*kappa*g^2*C2 (test_draft_gaugemass). Required fixes BEFORE running:
- Replace gh_vecmass.cpp:126 hot(0.8) with GH_COLD / annealed start + therm >= 10*tau + a hot-vs-cold
  agreement certificate (else T4 fakes a light vector deep in the frozen phase).
- If the SF channel is used at all, run it on a 16^3 x Lt=8 (or 20^3 x 8) ANISOTROPIC box, not 16^4, and
  read the R-ratio, not the m^2 fit. This is a GATE on the analytic mass, NOT a phase locator.
DO NOT run a full m_V(SF) L_s=20-24 grid scan mirroring the U(1) wedge campaign — that is days of lenore
time chasing a boundary FS says is a crossover.

**The expensive trap to AVOID:** leading with m_V, building an L_s=20-24 anisotropic m_V(SF) grid, and
reading a phase boundary off it. The U(1) saga + FS together guarantee that road produces either
both-massive (no contrast) or a false-massless floor artifact (phantom Coulomb).

---

## Appendix: ground-truth citations (verified 2026-06-20)

- gh_vecmass.cpp:126 — `hmc.U.hot(hmc.rng, 0.8)` hardcoded hot start (the T4 trap).
- gh_vecmass.cpp:165 — long-t tail "pure noise" note (the T5 sum-rule tail).
- gaugeboson_correlator.hpp:41-44 — photon_momenta + photon_mass_fit reused VERBATIM from U(1).
- gaugeboson_op.hpp:5-9, 94-98 — O = n^a F^a is a curl (Hermitian plaquette field strength).
- memory su2-discrete-BTBOBI-campaign-plan:19-21 — Tr(Phi F)/m_V = "negative control only, NOT a
  discriminator"; BANS "all bosons massive => discrete".
- memory su2-bt-three-gauge-phases:24-27 — weak<->Higgs boundary = freezing line beta_f(kappa), located by
  chi_plaq spike + LLR + hysteresis; matter ordering is an Elitzur crossover (DROP it).
- memory su2-llr-betaf-branch-pinning:44-50 — small-L LLR (L4 clean, L6 marginal) + FSS is the validated
  beta_f tool; L8 fails to RM saturation; trend k6 1.91->2.27->2.30.
- memory u1-coulomb-locator-photon-mass — L_s wall arithmetic, SF degeneracy, R-ratio fix, V(R) cross-check.
- memory u1-frozen-mgamma-hotstart-nonequilibration — the hot-start false-massless trap (tau_int ~80x).
