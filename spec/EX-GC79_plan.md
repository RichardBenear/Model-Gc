# EX-GC79 — controlled refinement of the t = 0 knot-pair force

2026-12-01 | EXPLORATORY | Claude | Planned at the PI's request (2026-12-01 13:22 UTC, "go ahead and plan GC79"), after EX-GC78 and the Codex review `review/EX-GC77-78_codex_review.md`. PI go-ahead 2026-12-01 13:37 UTC ("go ahead"). **Cap 8 core-h** (expected about 5). Our construction; not LaViolette's Model G and not Chain Theory. The Skyrme knot is a reference matter model, not Model Gc.

## Why

78 measured the field-induced force on the lower knot of a pair, on an identical matter state with the fields on and off. It gave R₀(4) = 1.0038 at h = 0.2 and 0.9999 at h = 0.15. The review accepted the control but pointed out that the two spacings also changed the separation (9.2 → 9.3), the grid parity (the odd grid dropped its midplane from both halves) and the rest-knot source. It also noted there is no single-knot baseline and that the moving pair's velocity was summed rather than built by the product rule. Two points with a sign change fix no convergence law.

This study repeats the measurement on a controlled refinement series, h = 0.2, 0.15, 0.12, 0.1, with everything else held fixed, and adds the review's checks. The question is whether R₀(4) → 1 as h → 0, i.e. whether the lattice's coincidence-counting rule, with λ = 4, gives a moving bound pair GR's co-moving gravity in the continuum limit.

## Setup (frozen)

- **Geometry, identical at every h.** d = 9.6 (a whole number of 2h at all four spacings). Rest-knot box half-width 7.2, matter half-width d/2 + 7.2 = 12.0, field half-width 16.2. All grids odd (matter n = 121, 161, 201, 241; field 163, 217, 271, 325), knot centres on sites. G = 0.01, u = 0.2, same orientation, separation across the motion.
- **Rest knots.** Rebuilt at all four spacings by 75's optimizer (26A2, hedgehog start, 300 iterations) on the 7.2 box. SHA and energies recorded. (The PC and cloud rest knots of 75–78 differ in box and history; one recipe now.)
- **Halves.** Lower and upper half-box sums, with the midplane counted ½ to each (the review's parity point).
- **Moving pair velocity.** Product rule of the quaternion product, q̇ = q̇_a q_b + q_a q̇_b. A finite-difference check of the boosted pair at h = 0.2 (written before this plan, no force evaluated) matches it to 5e-9; 78's summed velocity differs by 1e-3 of |q̇|.
- **Fields.** 76–78's self-consistent co-moving solve (8 residual iterations, analytic faces).
- **Force.** dP_y/dt at t = 0 of each half by a symmetric ±δt RK4 step (δt = 0.005 registered, 0.01 check), with the fields on and with flat fields (N = 1, β = 0) on the identical (φ, φ̇); F_grav = F_on − F_off.
  - **New, for memory.** In the step the fields move linearly in time on the matter grid (N + tṄ, β + tβ̇, with Ṅ = N⁴g and β̇ = N g_B as in the field equations) instead of being RK4-evolved on the field grid. This is the same derivative to O(δt²). 78's full step needed 8.6 GB at h = 0.15 and would need about 29 GB at h = 0.1. Check C5 compares the two methods wherever the full step fits (h = 0.2, 0.15).
- **Jobs.**
  - **A (refinement):** at each h, pair rest, pair u = 0.2 λ = 4, λ = 3; and the same three with the lower knot alone (single-knot baselines). 24 jobs.
  - **B (velocity preparation):** at h = 0.2, the moving pair with 78's summed velocity, λ = 4 and 3. 2 jobs.
  - **C (separation):** at h = 0.2 in a fixed larger box (matter half-width 12.8), pair and single at rest for d = 8.0, 9.6, 11.2. 6 jobs.
- **Scores.** R₀(λ, h) = γ F_grav,lower(mov, λ) / F_grav,lower(rest), as 78. λ*(h) = 4 + (R₀(4) − 1)/|R₀(4) − R₀(3)|. Registered extrapolation: least-squares R₀(λ, h) = R∞(λ) + a h² over the four h, and λ*∞ from R∞(4), R∞(3). A three-term fit R∞ + a h² + b h⁴ is reported as a reading. Newton = κQ₀²/(4πd²) with the rest pair's in-well lower-half Q₀.
- **Code.** `src/exgc79.py`, runner `src/run_exgc79.py` (resumable, builds the rest knots first), `src/exgc79_summary.py`, `src/exgc79_recompute.py`.

## Predictions (written before any 79 force)

| | Quantity | Prediction | Basis |
|---|---|---|---|
| P1 | R₀(4) − 1 at every h | within ±0.004 (H_GR band) | 78: +0.0038, −0.0001 |
| P2 | λ*∞ | 4.00 ± 0.05 | 75's source balance → 4 as h²; 78 |
| P3 | R∞(4) (h² fit) | 1.000 ± 0.002 | the continuum co-moving point model, R = 1 at λ = 4 |
| P4 | rest F_grav ÷ Newton, every h | 0.95 ± 0.04 | 78: 0.944, 0.964; 26F 0.90–0.96 |
| P5 | R₀(4) − R₀(3), every h | −0.039 ± 0.004 | 78: −0.039, −0.040 |
| P6 | single-knot F_grav ÷ pair F_grav, every job | within ±0.03 | a lone knot's field exerts no net force on itself, up to box asymmetry |
| P7 | separation exponent of the pair excess (pair − single), d = 8–11.2 | −2.0 ± 0.2 | inverse square |
| P8 | R₀(4) with summed minus product-rule velocity, h = 0.2 | within ±0.001 | the 1e-3 velocity difference above |
| P9 | upper-half F_grav ÷ (−lower), every pair job | 1 ± 0.01 | momentum balance of the pair |

**H_lat alternative** (the lattice-charge point model of 76): R₀(4) − 1 ≈ +0.006 to +0.018 at h = 0.2 falling as h², with R∞ = 1 as well. What would count against the counting rule is R∞(4) away from 1 (P3 failing with a well-resolved fit).

**Disclosure.** Seen before this plan: all of 76–78, including 78's R₀ values and the review. Not seen: any force on the new geometry, the new rest knots, or any h = 0.12 or 0.1 result. A method check (light step against full step) is run on 78's old h = 0.2 geometry with 75's knot before the plan is committed; it is in `results/EX-GC79/method_check_78geometry_h0.2_mov4.json`: the light step matches the full step to 3e-8 relative (F_on and F_off), and F_grav = 1.7349e-4 against 78's 1.7349e-4 for the same job (peak memory 3.7 GB with both methods).

**Decision rule (reading).**
- P3 passes and the h² fit is good (residuals below 0.001) → the continuum limit of the moving bound pair is GR's R = 1 at λ = 4.
- P3 fails with a good fit → the shift sector is missing something even for bound bodies.
- A poor h² fit (residuals above 0.001, or the h⁴ term changing R∞ by more than 0.002) → the convergence is not yet in the asymptotic regime; report both fits and make no limit claim.

## Checks

- **C1.** Final field residuals below 1e-9.
- **C2.** F_grav at δt = 0.01 and 0.005 agree to 1e-4 relative.
- **C3.** Matter SHA unchanged between on and off evaluations (asserted).
- **C4.** Rest-knot SHAs recorded; projected gradient reported.
- **C5.** Linear-field step against 78's full step (h = 0.2, 0.15): F_on and F_off agree to 1e-4 relative.
- **C6.** Box check: the d = 9.6 rest pair in the 12.8 box against the 12.0 box, |ΔF_grav|/F_grav reported (reading).

## Recompute

`src/exgc79_recompute.py` rebuilds R₀, λ* and the h² extrapolation from the raw F_on, F_off at δt = 0.01, using the antisymmetric pair force (lower − upper)/2 instead of the lower half alone, with a closed-form least-squares line. Shared with the main path: the records, kernel and state construction.

## Budget

Measured: 78's h = 0.15 job took about 6 min. Estimate here (bigger box, light step, the full-step check at h ≥ 0.15): about 0.5 core-h at h = 0.2 (14 jobs), 0.7 at h = 0.15, 1.3 at h = 0.12, 2.2 at h = 0.1, plus about 0.3 for the four rest knots. **About 5 core-h; cap 8.** Memory: the light step keeps h = 0.1 to about 11 GB (estimate; to be measured before the h = 0.1 jobs); h = 0.1 runs one job at a time. Cloud (4 cores, 15 GB) if h = 0.1 fits; otherwise h = 0.1 moves to the PI's PC (32 GB).

## Not done

Relaxed states, other speeds and orientations, B = 2 knots.
