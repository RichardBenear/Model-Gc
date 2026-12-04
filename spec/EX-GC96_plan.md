# EX-GC96 plan — equivalence principle for bound knots: are active charge, passive charge and inertia the same?

2026-12-03 | EXPLORATORY | Claude | Planned at the PI's request ("yes", 22:13 UTC, to writing the equivalence-principle plan suggested after GC95). **PI go-ahead 2026-12-03 22:19 UTC ("run 96"), default 2 core-h cap (in-run stop 1.8).** **PI CLOSED 2026-12-04 02:27 UTC (Richard: "close 96 and 97").** Our construction; not LaViolette's Model G and not Chain Theory. The Skyrme knot is a reference matter model, not Model Gc.

## Why this study (link to the goal)

GC95 showed that two identical bound knots attract through the DK-induced lapse field as 1/d² in every direction. The strength came out 4.4% below the forecast. A post hoc check traced the gap to the knot's **passive** charge, its response to a lapse gradient: it is 0.9575 of its **active** charge (Q_a = Σ∂H/∂N, which sources N) at h = 0.2, and 0.9775 at h = 0.15.

In GR, three quantities are the same:
- **active gravitational mass** (how strongly a body sources gravity);
- **passive gravitational mass** (how strongly it feels gravity);
- **inertial mass** (how hard it is to accelerate).

If active ≠ passive, two *different* bodies pull on each other unequally, so momentum is not conserved (Newton's third law fails). If passive ≠ inertial, different bodies fall at different rates (universality of free fall fails). Identical knots, as in GC95, cannot see either failure.

**Question:** in this lattice mechanism (counted lapse, Skyrme knots as bodies), are the three masses equal for every kind of body, at least as h → 0? This covers:
- a relaxed knot;
- a squeezed knot and a stretched knot that carry internal stress.

## Physics expectation (continuum GR, weak static field, isotropic metric as in 51–74)

For a body at rest in a lapse N = 1 + φ with γ = 1, stress–energy conservation gives the instantaneous force F = −∇φ ∫(ρ + Σ_i T_ii) = −∇φ Q_a. So **passive = active at every instant**, including for stressed, oscillating bodies.

The inertial mass of a stressed body along x is Laue's M_i = E + ∫T_xx. For an isotropically stressed body that is E + (Q_a − E)/3, so M_i equals Q_a only when the stress averages to zero (virial).

So GR predicts:
- **(i)** Q_p = Q_a for all bodies at all times;
- **(ii)** M_i = E + (Q_a − E)/3;
- **(iii)** the instantaneous free-fall rate is a/g = −Q_a/M_i. That differs between stressed bodies at t = 0 and agrees only on time average. The time average is not tested here; it needs long runs (82 showed a breathing period of about 8).

The lattice versions are expected to differ from these by O(h²).

## Bodies and grids (frozen)

- **Relaxed B = 1 knot:** 80's tightened stage-2 rest knots (projected gradient about 2.5e-8) at h = 0.2, 0.15, 0.12, 0.1. These are the L = 7.2 files `local_raw/EX-GC80/rest_B1_h{h}_L7.2_s2.npy`, SHA-checked against `results/EX-GC80/knot_h{h}_s2.json`. They are padded into a 9.6 box as in 82.
- **Squeezed and stretched knots:** 82's construction at each h.
  - The relaxed knot rescaled by s_c = 0.90 (squeezed).
  - s_d chosen by bisection so that E(s_d) = E(s_c) (stretched).
  - Equal energies, opposite stress: in 82, Q_a/E was 1.163 and 0.953 at h = 0.2.
- **Coupling:** 75's weights (kinetic N⁻⁴, N⁻²; gradient 1, N²), as in GC95. The same stencils `accel75` and `dens75`.

## Measurements (all at t = 0, bodies at rest unless boosted)

For each body and each h:
- **E and Q_a.**
  - E = lattice energy at N = 1.
  - Q_a = Σ ∂H/∂N (the `dens75` lapse charge, 2E₄ at rest). It is checked against central finite differences of H in N at 8 sites, ≤ 1e-6 relative.
- **Passive charge Q_p.**
  - The body sits in an imposed uniform gradient N = 1 + g y, with g = ±1e-4.
  - Q_p = −[dP_y/dt(+g) − dP_y/dt(−g)]/(2g). P_y is the whole-box lattice momentum (`dens75` P) and the rate comes from GC95's ±δt RK4 estimator at δt = 0.005 and 0.0025.
  - Using ±g cancels any g-independent momentum change, such as the stressed bodies' own breathing in the box. Linearity is checked with g = ±5e-5 (≤ 1e-6 relative).
- **Inertial mass M_i.**
  - The body is boosted along x with u = 0.05 and 0.1 using 75's boost.
  - M_i = lim P_x/(γu), with u² Richardson.
  - This uses the same lattice momentum as Q_p, so Q_p/M_i is the lattice free-fall rate.
- **Free-fall cross-check** (reading, relaxed knot at h = 0.2 only). Release the knot in N = 1 + g y (g = ±1e-3), evolve to t = 1, and fit the energy-centroid acceleration. Compare it with −g Q_p/M_i. This tests whether the momentum estimator describes actual motion.
- **Third-law pair (h = 0.2 and 0.15).**
  - A squeezed knot (lower) and a stretched knot (upper), axis d = 10, in the DK-induced field exactly as in GC95 (κ₀, same Green function, same calibration code).
  - Measure the force on each knot from its own half-box (midplane weight ½): F_l toward the upper knot, F_u toward the lower knot.
  - Use fields on minus off on identical matter. Each knot's actual-strength charge comes from its own isolated field solve.
  - **Prospective forecast (frozen from the single-body records before the pair runs):** F_l/F_u = [Q_p(sq) Q_a(st)] / [Q_p(st) Q_a(sq)].

## Predictions (scored)

| | Quantity | Prediction | Role |
|---|---|---|---|
| P1 | checks: Q_a FD ≤ 1e-6; Q_p linear in g ≤ 1e-6 and δt-stable ≤ 1e-5; the relaxed h = 0.2 knot's Q_p/Q_a reproduces GC95's 0.957523 within 1e-3 (a different knot file and box) | holds | measurements sound |
| **P2** | **active vs passive, relaxed knot:** δ_ap(h) = 1 − Q_p/Q_a over h = 0.2, 0.15, 0.12, 0.1 follows A hᵖ with p = 2.0 ± 0.4, and its h → 0 extrapolation is within ±0.005 of 0 | holds | the active/passive gap is a lattice artefact that vanishes |
| **P3** | **stress feels gravity as it sources it:** the stress response ratio Σ = [Q_p(sq) − Q_p(st)]/[Q_a(sq) − Q_a(st)] extrapolates (same fit form) to 1.00 ± 0.05 | holds | GR's passive = active also for stressed bodies |
| **P4** | **inertia, Laue:** for all three bodies, M_i/[E + (Q_a − E)/3] extrapolates to 1.000 ± 0.005 | holds | inertial mass includes stress as in GR |
| **P5** | **third law, unequal bodies:** measured F_l/F_u vs the frozen forecast from single-body charges, within 0.5% at both h | holds | the single-body active/passive charges predict a pair of *different* bodies |
| P6 | the same pair: \|F_l/F_u − 1\| at h = 0.15 is below that at h = 0.2 by the factor (0.15/0.2)^(p ± 0.4), using p from P2 | holds | the third-law violation is lattice-only |

Fits use the four spacings with least squares in log δ vs log h, where δ has one sign; otherwise the fit is linear in h². A P2–P4 extrapolation is **unresolved** if the four points are not monotonic in h.

**Readings (not scored):**
- M_i/E and Q_p/M_i (the instantaneous free-fall rate) per body and h, with the GR value −Q_a/M_i.
- The free-fall cross-check.
- The pair's absolute forces vs GC95's forecast machinery.
- E₂/E₄ (lattice virial) per body.

## Frozen interpretation

- **P2–P5 pass:** in this mechanism, active, passive and inertial masses agree for relaxed and stressed bodies as the lattice is refined, with GR's stress terms. The GC95 amplitude gap is a discretisation effect that vanishes. Third-law imbalances between different bodies are predicted by single-body charges and also vanish as h → 0. This closes the static equivalence-principle question for this matter model. Next would be the time-averaged free fall of breathing bodies (a long run) and moving sources.
- **P2 or P3 fails with a nonzero extrapolation:** active ≠ passive survives refinement, so the coupling (75's weights plus the counted lapse) violates the third law for these bodies. That is a finding about the mechanism. Diagnose it by deriving the force from the same lattice action as the charge (a variational stencil); that becomes a separate study.
- **P4 fails:** the lattice momentum does not carry Laue's stress term. Check the momentum density's definition against T^{0i} before reading this physically.
- **P5 fails while P2–P4 pass:** the pair imbalance is not set by single-body charges. Check overlap, fields and cut baselines as in GC95.

## Budget

- t = 0 measurements are cheap: about 8 stencil calls per force estimate.
  - Per body and h: 4 gradient estimates plus 2 boosts.
  - At h = 0.1, 9.6 box (n = 193), about 8 s per call (82), so about 5 min per body.
  - All four spacings and three bodies: about 0.4 core-h.
- Third-law pairs at h = 0.2 and 0.15 (GC95 machinery, with the box sized for the stretched knot): about 0.1 core-h.
- Free-fall cross-check (h = 0.2, t = 1, 2 runs): about 0.1 core-h.
- Total about 0.6–0.8 core-h; 1.0–1.4 with GC84's parallel slowdown factor. **Cap 2 core-h** (default), in-run stop at 1.8, 2 workers.

## Limits

- Instantaneous (t = 0) relations only. The time average for breathing bodies, where GR's free-fall universality actually lives, is not tested.
- One matter model (B = 1 Skyrme; B = 2 not included).
- Weak static fields; 75's coupling weights.
- Lattice momentum as defined by `dens75`.
- The third-law pair at one separation and two spacings.

## Implementation notes (before production, 2026-12-03)

- Code: `src/exgc96.py` (stages `single`, `forecast`, `pair`), reusing 75's kernel, 82's state construction (82's code with the 9.6 box; equal-energy states cached in `results/EX-GC96/states/`) and GC95's Green function, field solve and calibration.
- **Q_a FD check:** at 8 sites (the 4 largest |q| and 4 random inner sites with |q| ≥ 1e-3 max|q|, seed 96), by central differences in that site's N with step 1e-3, summing H over a 5³ window around the site. At rest H is quadratic in a site's N, so the step only matters for round-off. A development run with step 1e-4, a whole-box sum and sites down to 1e-6 max|q| gave 1.5e-6, which is round-off; the revised check gives 1.2e-11 on the relaxed h = 0.2 knot. Disclosed as a change of check method, not of the bound.
- **Development run (relaxed h = 0.2, discarded and re-run in production):** Q_p/Q_a = 0.957582 (GC95: 0.957523), g-linearity 2.5e-12, δt change 1.1e-7, M_i/Laue 0.9943. 52 cpu-s.
- **Q_p** uses g = ±1e-4 at δt = 0.005 and 0.0025, and g = ±5e-5 at δt = 0.005; whole-box weights.
- **M_i:** 75's boost (26B's cubic-spline Lorentz boost of the t = 0 configuration), P_x at N = 1; M_i = (4 M(0.05) − M(0.1))/3. This boosts the instantaneous configuration (ṗ = 0) as if static, so it measures the snapshot's momentum, which is what Laue's E + ∫T_xx describes.
- **Free fall:** relaxed h = 0.2, g = ±1e-3, RK4 δt = 0.005 to t = 1, readouts every 0.05 (energy centroid with N = 1 density, and P_y).
- **Pair:** squeezed knot at y = −j h, stretched at +j h, each in its 9.6 box, product ansatz; pair box half-width j h + 9.6. j = 25 at h = 0.2 (d = 10.0) and j = 33 at h = 0.15 (d = 9.9, the nearest grid separation). Lower and upper half-box weights (midplane ½); F_l = +rate of P_y in the lower half, F_u = −rate in the upper half, fields on minus off, δt = 0.005 (0.01 for the δt check), solve tolerances 1e-12/1e-10 as in GC95. κ₀ and ε from GC95's frozen calibration.
- **Forecast note:** with the actual-strength (self-field) factor taken as a common factor on each knot's active and passive charge, the frozen ratio formula is unchanged, because the factors cancel. The isolated actual-strength charges and the active–active force are recorded as readings.
- In-run stop 1.8 core-h (summed over records), 2 workers.
