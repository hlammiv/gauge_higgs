# (beta, kappa) phase diagrams, SU(2) -> 2T and 2I, orbit-locked (2026-12-22). Figure: phase_diagram_2T_2I.png
Both have ONE line, from (beta_c(H), kappa = inf) to (beta = inf, kappa_c), first order everywhere it was measured.

| | 2T (spin 3) | 2I (spin 6) |
|---|---|---|
| kappa = inf end | 2.1545(28) Higgs, 2.1547(1) pure | 5.6599(69) Higgs, 5.6614(4) pure |
| beta = inf end, kappa_c | 0.5065(10) | 0.5485(10) |
| energy jump there (phi.phi') | about .18 to .27 (weak) | about .12 to .39 (strong) |
| runs | 136/136 | 133/133 |

- **beta = inf end:** half-ordered starts (slab), L=12, one seed per kappa (2I also L=8, three seeds: switch at .546-.547). Error = one kappa step, not a full finite-size analysis. Runs in `spin_slab/`.
  These were added after the planned grids: the 2I grid (.560-.600) lay entirely above kappa_c, and hot starts there only showed how long the disordered phase survives.
  **Correction:** the 2T end was called gentle/continuous from L=8. At L=16 hot and cold starts differ at kappa = .508 and .510, and L=12 slabs jump, so it is first order.
- **Ramps:** middle of the hot-cold interval +- half of it. The largest is 2I beta=7: 3.05(33), where the mixed-phase value is about 2.9. L = 8, 12 (2T) and 6, 8 (2I) agree.
- **Polyakov loop** (L = 8, 12, 16): confined side falls as L^-3/2 (.018, .0097, .0061), i.e. pure noise around zero. Frozen side stays large (kappa=8, 1.03 beta_c: .876, .820, .767, a steady
  factor per unit length, as for a deconfined heavy charge). 2T: kappa = 4, 8, 20 at .8-1.3 beta_c; exception kappa=4, .97 beta_c, L=8, 12 slightly high, gone at L=16.
  2I: only at beta 2.0, 2.2 and 6.4, 7.0. **Between beta 2.2 and 5.7 confinement of the 2I theory is not tested directly**; it rests on seeing no other transition.
- All of this is for the Higgs locked to its orbit. 2T at finite potential was checked separately (`stage4_5_result.md`); 2I was not.
- To sharpen: mixed-phase beta_c at kappa = 1.5-3.

**Update 2026-12-23:** the kappa = 1.5-3 points for 2T are in docs/stage10_result.md, the 2I potential in docs/stage11_result.md, scaling in docs/stage9_result.md. Newest numbers: docs/matching_reference.md.
