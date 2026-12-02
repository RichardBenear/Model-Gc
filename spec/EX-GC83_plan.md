# EX-GC83 — does the lattice close the dilation balance? (plan)

2026-12-02 | EXPLORATORY | Claude | Written at the PI's request (2026-12-02 17:42 UTC: "plan that test for GC83 but don't run it yet"), following item 1 of the Codex EX-GC82 review. **Not run; needs the PI's go-ahead.** Requested cap: 3 core-h (cloud). Our construction; not LaViolette's Model G and not Chain Theory. The Skyrme knot is a reference matter model, not Model Gc.

## Why

82's mechanism reading rests on the continuum identity Q = E + dD/dt (D = Σ x·P): stress sources gravity, and for a bound body D stays bounded, so stress averages out. On the lattice that identity drifted by 0.03E (82 P4 failed), and the review pointed out that the core aperture also needs a surface term. Before paying for many breathing cycles, this study finds out where the drift lives. There are three candidates, and they mean different things for the mechanism:

- **F, lattice momentum non-conservation.** The lattice has only discrete translations, so the canonical momentum P need not obey a local continuity law. If F is large and does not shrink with h, the substrate itself does not carry momentum the way the dilation argument needs. That would be a finding about the substrate.
- **ρ_src, source stress ≠ dynamical stress.** The lapse source counts stress as q − H (from ∂H/∂N). The matter's own momentum flux is the stencil's stress tensor T_ij. On the lattice these are two different discretisations of the same continuum quantity. If they differ by a state-dependent O(h²) amount, then what gravitates is not exactly what the dynamics virialise. The bound-body cancellation then holds only up to a lattice active-mass excess that depends on the body's shape.
- **B, surface flux.** For the core (r < R) the identity carries −∮ x_i T_ji n_j. This is bookkeeping, not physics, but 82 did not record it.

## Decomposition (frozen)

For any aperture V (whole box; r < 4; r < 6), with all quantities from the 75 stencil at N = 1, β = 0:

  Q_V − E_V = Ḋ_V − B_V − F_V + ρ_src,V

where
- **Ḋ_V = Σ_V x·Ṗ**, with Ṗ computed exactly at an instant by the chain rule, Ṗ = [P(p + εv, v + εa) − P(p − εv, v − εa)]/(2ε) with a = the stencil acceleration, ε = 1e-4 (projected states). There is no time differencing.
- **T_ij(x)**: the stencil's own per-site momentum flux, the eight-orientation continuum-form stress of `exgc26b2.fields` (its S_ij) at the same site, flat metric.
- **f_c(x) = Ṗ_c + Σ_j [T_jc(x + e_j) − T_jc(x − e_j)]/(2h)**, the lattice force density: zero if the stencil's momentum obeys local continuity with flux T. **F_V = Σ_V x·f.**
- **S_V = Σ_V T_ii**, and **B_V = −Σ_V x·(∇·T) − S_V**, the discrete surface term (summation by parts). For the whole box B ≈ 0 when the tail at the wall is negligible; this is recorded, not assumed.
- **ρ_src,V = Σ_V (q − H − T_ii)**, the difference between the source's stress and the dynamics' stress.

Every term is measured; none is defined as a remainder. **Closure check:** Q_V − E_V − (Ḋ_V − B_V − F_V + ρ_src,V) = 0 to rounding (1e-10 E). This is an algebraic identity of the definitions and catches coding errors only.

## Runs

- **States:** 82's rule (s_c = 0.90, s_d by bisection to equal lattice E, relaxed s = 1) from 80's stage-2 knots, on a 9.6 matter box, at h = 0.2 (97³; 82's states reused, SHA-checked) and **h = 0.15 (129³; new)**.
- **Evolution:** flat RK4, dt = 0.05h, T = 2 (the first quarter of the breathing cycle, where Q moves most: 82 had Q/E moving by 0.09–0.13 by t = 2). Full decomposition every 0.1 time units (21 snapshots per run); 82's quantities (H, q, D, ΣP, inner/outer splits) every 0.05.
- **Integrated balance:** D_V(2) − D_V(0) against ∫₀² (S_V + B_V + F_V) dt by the trapezoid rule on the 0.1 snapshots. This is the time-integrated check Codex asked for.
- 6 runs (3 states × 2 spacings).

## Predictions (written before any run)

My prior is that the stencil keeps momentum to O(h²) and that the 82 drift is mostly ρ_src. The predictions say so, with bands wide enough to be honest about not having computed any of these terms yet.

| | Quantity | Prediction | What it tests |
|---|---|---|---|
| P1 | exact Ḋ_box vs centred difference of 0.05-sampled D | agree to 2e-4 E | numerics of Ḋ (82 used differences) |
| P2 | max over t ≤ 2 of \|F_box\|, each state | ≤ 0.005E at h = 0.2 | lattice momentum continuity |
| P3 | max\|F_box\|(h 0.15) / max\|F_box\|(h 0.2), each stressed state | ≤ 0.75 (h² gives 0.56) | F is a discretisation error |
| P4 | ρ_src,box(t) − ρ_src,box(0) vs 82's ρ(t) − ρ(0) at h = 0.2 | equal to ±0.005E over t ≤ 2 | 82's drift is source-vs-dynamics stress |
| P5 | ρ_src,box(0): compressed minus stretched | ratio h 0.15 / h 0.2 ≤ 0.75 | the shape-dependent active-mass excess is O(h²) |
| P6 | core balances (r < 4, r < 6): max\|F_V\| | ≤ 0.005E, and \|B_V\| recorded | the core identity closes once the surface term is included |
| P7 | integrated balance, whole box and both cores | \|D_V(2) − D_V(0) − ∫(S + B + F)\| ≤ 1e-3 E | time-integrated consistency |

**Rival readings, stated in advance:**
- *Momentum balance fails on the lattice* (P2 or P3 fails): F carries the drift. The dilation argument for bound-body cancellation is then not available on this substrate without a different momentum definition. A long binding test would not be worth running until that is fixed.
- *Stress counted twice differently* (P2, P3 pass; P4 and P5 pass): the dynamics virialise the stencil stress T_ii, while gravity counts q − H. Their difference is a state-dependent lattice excess that shrinks as h². Bound bodies then gravitate as their energy plus that excess, and the multi-cycle test should read Q against E + ρ_src.
- *Neither* (P2, P3 pass but P4 fails): the drift is in time-sampling or the reference, and 82's P4 was a readout problem.

**Decision rule.** If P2, P3 and P4 pass, the record says: on this lattice the knot's momentum obeys local continuity to O(h²), and 82's identity drift is the gap between the stress the lapse source counts and the stress the dynamics carry. Then the next study is the multi-cycle binding test with that gap measured alongside. If P2 or P3 fails, the record says the lattice does not close the momentum balance for these states, and the next step is a momentum definition that does (for example the discrete-translation Noether charge of the stencil), not a longer run.

## Checks

- C1. The closure identity above to 1e-10 E at every snapshot.
- C2. Energy drift over T = 2: ≤ 1e-9 relative.
- C3. Total momentum: max Euclidean norm |ΣP| ≤ 1e-7 (82's 1e-8 bound failed at 2.6e-8 from interpolation asymmetry; the bound is loosened here before the run, not after).
- C4. ε-independence of Ṗ: ε = 1e-4 against 2e-4 at one snapshot per run, agreement 1e-6 E.
- C5. Separate recomputation of P2–P7 from saved per-snapshot sums by an independent script.
- C6. At t = 0, Ṗ from the chain rule equals ∂P/∂v·a (v = 0) to 1e-8 E.

## Budget

Measured on the cloud in 82: one acceleration 0.9 s at h = 0.2 on the 9.6 box; about 2.2 s expected at h = 0.15 (129³, scaled by site count). T = 2 needs 200 steps (h = 0.2) and 267 steps (h = 0.15), four accelerations each: about 0.2 and 0.65 core-h per state. The decomposition adds about 21 × (2 accelerations + 2 density calls + one NumPy stress pass) per run, under 0.1 core-h. Total about 2.6 core-h. A timing pilot (0.1 time units at h = 0.15) runs first; if its projection exceeds 3 core-h, the study stops and the PI is asked, as in 82.

## Limits

T = 2 only (about a quarter cycle), so this studies the balance, not the cancellation. Spherical stress only, B = 1, Skyrme reference matter, flat evolution (no gravitational feedback). The choice of T_ij as "the stencil's own flux" is one discretisation: a different flux definition changes F and ρ_src separately but not their sum. If P2 fails, that freedom is the first thing to check.
