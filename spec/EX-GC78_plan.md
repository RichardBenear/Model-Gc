# EX-GC78 — the t = 0 pair force with an identical-matter control

2026-12-01 | EXPLORATORY | Claude | PI go-ahead 2026-12-01 05:48 UTC ("go ahead and plan and run"), after EX-GC77. Runs in the cloud (4 cores). **Cap 2 core-h** (the exploratory default; expected well under 1). Our construction; not LaViolette's Model G and not Chain Theory. The Skyrme knot is a reference matter model, not Model Gc.

## Why

77 failed because its control was a *different* matter state. Each coupled pair and its κ = 0 control were relaxed separately, and the direct Skyrme push between the knots (about 2.5 Newton) changed with relaxation time, so coupled minus control was not gravity.

The fix is a control on the *same* matter state. At one instant, the lower knot's dP_y/dt is computed twice on identical (φ, φ̇): once with the self-consistent lapse and shift, once with flat fields. The difference is the force the fields exert, with the Skyrme push removed exactly. No evolution is needed, so knot breathing (76) and relaxation drift (77) do not enter.

The question is unchanged from 77: does the moving pair's R(4) − 1 shrink as h², like 75's lattice stress excess? If it does, the lattice's coincidence counting gives moving bound bodies GR's gravity in the continuum limit with λ = 4.

## Setup (frozen)

- **States.** 76's start, without relaxation: two B = 1 knots in the product ansatz, same orientation, at y = ∓d/2, at rest or boosted to u = 0.2 along x (26B boost), centred at x = 0. Matter half-width 11.6, field half-width 16, G = 0.01, NIT = 8 residual iterations with analytic co-moving faces (76/77 `solve_fields`).
- **Spacings.** h = 0.2 (d = 9.2, 75's rest knot) and h = 0.15 (d = 9.3, 77's D2). At h = 0.15 the cloud holds 75's rebuild of the rest knot, not 26E2's (77's D1 in reverse); the record names which was used, by SHA.
- **Jobs per spacing.** rest (λ irrelevant at rest), mov4 (λ = 4), mov3 (λ = 3).
- **Force.** 77B's exact dP_y/dt of the lower knot by one RK4 step forward and one back, δt = 0.005 (registered) and 0.01 (check).
  - F_on: the full state with the self-consistent fields, κ = 4π·0.01.
  - F_off: the identical (φ, φ̇) with N = 1, β = 0, κ = 0. The matter arrays' SHA is checked unchanged between the two.
  - F_grav = F_on − F_off.
- **Scores.** R₀(λ) = F_grav(mov, λ) ÷ F_grav(rest) × γ (77's convention). λ* = 4 + (R₀(4) − 1)/|R₀(4) − R₀(3)|. Newton = κQ₀²/(4πd²) with the rest pair's in-well Q₀.
- **Code.** `src/exgc78.py` (reuses `exgc77`), `src/exgc78_summary.py`, `src/exgc78_recompute.py`.

## Predictions (written before any 78 number)

| | Quantity | Prediction | Basis |
|---|---|---|---|
| P1 | λ*, h = 0.2 | 4.186 ± 0.06 | 75's frozen source balance (carried from 76/77) |
| P2 | R₀(4), h = 0.2 | 1.006–1.018 (H_GR: 1.000 ± 0.004) | 76's point model, carried |
| P3 | h² ratio [R₀(4, 0.15) − 1] ÷ [R₀(4, 0.2) − 1] | 0.56 ± 0.15 | 75's h² scaling, carried from 77 |
| P4 | rest F_grav ÷ Newton, each h | 0.93 ± 0.05 | 76's P4 (26F's pull at these separations) |
| P5 | slope R₀(4) − R₀(3), each h | −0.038 ± 0.006 | 76's P3 |

**Disclosure.** Seen before this plan: 76's post hoc early window (R(4) 1.005–1.008, λ* 4.13–4.18, rest 0.94 Newton) and 76's T = 0.3 pipeline test (R(4) = 1.004), both from these same unrelaxed starts but with an evolved control; 77's post hoc λ-difference (slope −0.037 / −0.040 from relaxed states). All predictions are carried unchanged from 76/77; none was tuned.

**Decision rule (reading).** As 77: P3 passes and R₀(4, 0.2) − 1 ≥ 0.004 → the pair's excess is the lattice stress artefact and the bound-body continuum limit is λ = 4. R₀(4) within 0.002 of 1 at both h → already GR-like. Ratio above 0.85 → the excess does not go away with h.

**Limitation stated in advance.** Unrelaxed knots are not in equilibrium in their wells. The t = 0 force is a property of this instantaneous state; if the knots' shape matters at the 0.5% level, R₀ carries that. 76's early window (evolved, same starts) is the comparison.

## Checks

- **C1.** Final field residuals below 1e-9.
- **C2.** F_grav stable between δt = 0.01 and 0.005 to 1e-3 relative.
- **C3.** Matter SHA unchanged between the on and off evaluations (asserted in code).
- **C4.** The rest knot SHA matches one of the two known h = 0.15 knots, and 75's at h = 0.2.

## Recompute

`src/exgc78_recompute.py` rebuilds R₀, λ* (by a least-squares line in λ) and the h² ratio from the raw F_on/F_off at δt = 0.01. Shared with the main path: the records, kernel and state construction.

## Budget

Each job is one field solve plus eight RK4 steps. Six jobs, one at a time (h = 0.15 needs about 7 GB). Cap 2 core-h.

## Not done

Relaxed states, h = 0.1, other separations and orientations.
