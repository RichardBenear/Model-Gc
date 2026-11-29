# EX-GC76 — the knot pair test: does a bound body's co-moving pair need λ = 4?

2026-11-29 | EXPLORATORY | Claude | PI go-ahead 2026-11-29 19:12 UTC: "let's do the K3 on my PC. I'm not concerned about the core-hours so we can set it to a high safe number." This is EX-GC75's K3. Runs on the PI's PC. **Cap: 60 core-h** (expected about 34). Our construction; not LaViolette's Model G and not Chain Theory. The Skyrme knot is a reference matter model, not Model Gc.

## Why

72–74 showed that free wave packets miss R = 1 because they spread and carry stress. A bound knot does neither. 75 found that the knot's lapse charge is ∫(T⁰⁰ + Tⁱⁱ), with a lattice stress excess that shrinks as h², and froze a pair prediction from it.

This study measures the co-moving pair ratio R at λ = 4 and λ = 3 for two knots. It answers whether the lattice knot pair behaves like a continuum bound body (R(4) = 1) or like a body carrying its lattice stress (R(4) above 1 by about 1%).

## Setup (frozen)

- **Matter.** 75's kernel and weights (N⁻⁴, N⁻², 1, N²; coupling −β·P); 75's h = 0.2 rest knot (identical to 26E1's, SHA-256 checked); 26B boost.
- **Pair.** Two copies in the product ansatz, same orientation (as 26F), at y = ∓4.6 (separation d = 9.2 across the motion), moving along x at u = 0.2 (or at rest). Start x₀ = −uT/2. Matter box half-width d/2 + 7 = 11.6 (n = 117).
- **Fields.** 75's lapse and shift (site PN2 source N²P), G = 0.01 (κ = 4πG), field box half-width 16 (n = 161).
  - **New: self-consistent start.** The nonlinear co-moving residual op(N, f)/h² − κq − (u²/N)∂ₓ(∂ₓf/N), and the same for β, is driven below 1e-10 by linear co-moving corrections. The in-well charges are refreshed each iteration (8 iterations, converging by about ×20 per iteration in a cloud test).
  - **New: analytic faces.** The faces carry the analytic co-moving far field of two point charges (the in-well Q and J of each knot), moved with the knots each step. This replaces 75's zero walls.
- **Time.** T = 8, dt = 0.01, records every 0.1.
- **Observable.** ΔP_y(t) of the lower knot (the y < 0 half of the canonical momentum), coupled run minus its κ = 0 control from the identical start. The control removes the direct Skyrme push (26F). F₁ is the linear coefficient of a quadratic fit over the full window (67's estimator).
  - R = F₁(u)/F₁(0)/√(1 − u²), with u the boost parameter.
  - R_E uses the control's measured centroid speed instead (reading).
  - λ* = 4 + (R(4) − 1)/|R(4) − R(3)|.
- **Code.** `src/exgc76.py`; runner `src/run_exgc76.py`. On Windows the kernel is built with MSVC, as for 26D–26F.

## Runs (5, in parallel on the PC)

| job | u | κ | λ |
|---|---|---|---|
| rest_c | 0 | κ | 4 |
| rest_0 | 0 | 0 | — |
| mov_c4 | 0.2 | κ | 4 |
| mov_c3 | 0.2 | κ | 3 |
| mov_0 | 0.2 | 0 | — |

## Predictions

The knot charges below were computed before any pair run (`results/EX-GC76/prerun_statics.json`).
- **Rest knot.** Q₀ = 1.2794 flat, 1.2574 in its pair's well.
- **Moving knot (u = 0.2).** Q = 1.3547 and J = 0.2489 flat; 1.3279 and 0.2365 in the well.

The linear co-moving point-source model of our own field equations gives R(λ) = γ²(Q² − λJ²)/Q₀², which is exactly 1 at λ = 4 for dust.

| | Quantity | Prediction | Basis |
|---|---|---|---|
| P1 | λ* | 4.186 ± 0.06 | **frozen by 75** (4/η from K1, 69's relation) |
| P2 | R(4) | 1.006–1.018 | point model with flat charges (1.0101) and in-well charges (1.0143), ± 0.004 |
| P3 | dR/dλ = R(4) − R(3) | −0.038 ± 0.006 | point model (−0.0394 flat, −0.0369 in-well) |
| P4 | rest F₁(0) ÷ κQ₀²/(4πd²) (in-well Q₀) | 0.93 ± 0.05 | 26F's pull, 0.90–0.96 of Newton at these separations |

**Alternative H_GR.** The lattice knot acts as a continuum bound body: R(4) = 1.000 ± 0.004 and λ* = 4.00. P2 and H_GR do not overlap.

**Decision rule (reading, no gate).**
- R(4) ≤ 1.004: the pair behaves as a stress-free body, and the lattice stress excess does not reach the pair force.
- R(4) ≥ 1.006: the force follows the lattice charges. Then the h² scaling from 75 says R(4) → 1 as h → 0, which would need an h = 0.15 run to confirm (a separate go-ahead, about ×3.2 the cost).
- In between: inconclusive.

Readings:
- F₁ on t ≥ 2 as well as the full window.
- R_E.
- The in-well charges over time.
- The two knots' separate ΔP_y; by symmetry these should be equal and opposite.
- Energy in the controls.

**Pipeline test (disclosed).** After the predictions above were written, and before this plan was committed, all five runs were run in the cloud to T = 0.3. The point was to test the code and scoring end to end. Results: R(4) = 1.0038, slope −0.0390, λ* = 4.10, rest pull 0.944 of Newton, C3–C5 pass. They are kept in `results/EX-GC76/pipeline_test_T0.3.json`. They are a 0.3-unit window, not the registered T = 8 result. The predictions above were not changed after seeing them.

## Checks

- **C1.** The rest state's SHA-256 equals 75's and 26E1's.
- **C2.** The kernel library loads, and 75's C1 equality (new kernel = 26E1 at N = 1, β = 0) is re-run on the PC before the pair runs.
- **C3.** Initial residuals are below 1e-9 for every coupled run.
- **C4.** The control energies are conserved to 1e-8.
- **C5.** The upper knot's ΔP_y is −(lower) to 2%.

## Recompute

F₁ by an explicit design matrix, full window and t ≥ 2, from the stored ΔP_y. R, slope and λ* are rebuilt from those numbers by `src/exgc76_recompute.py`. The point-model predictions come from a second script reading only `prerun_statics.json`. Shared: kernel, rest state, `run`.

## Budget

- Cloud timing (uncontended): coupled pair 1577 core-s per time unit, control 622.
- PC (×2.4 under load, from 72): coupled about 8.4 h, control about 4.1 h. That is 3 × 8.4 + 2 × 4.1 ≈ 34 PC core-h, with wall time about 9 h when the five run in parallel.
- **Cap 60 core-h**, per the PI.

## Not done

h = 0.15, other separations, and other orientations.
