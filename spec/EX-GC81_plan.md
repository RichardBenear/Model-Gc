# EX-GC81 — crossing the weak-field and continuum limits of the moving knot-pair force

2026-12-02 | EXPLORATORY | Claude | PI request and go-ahead 2026-12-02 03:58 UTC ("yes, go ahead with the gc81 plan and run it"), after EX-GC80 and its Codex review (`review/EX-GC80_codex_review.md`). Cloud. **Cap 6 core-h** (expected about 3.8). Our construction; not LaViolette's Model G and not Chain Theory. The Skyrme knot is a reference matter model, not Model Gc.

## Why

80 found that halving G (0.01 → 0.005) at h = 0.15 raises R₀(4) by 0.0033, far more than the knots, separation or box. Read post hoc, the weak-field pair follows its lattice charges, and 79's R∞(4) = 0.995 would be a finite-G effect. The review accepted the G dependence but pointed out:
- 0.995 (h → 0 at fixed G) and 1.006 (G → 0 at fixed h) are different single limits; neither is the weak-field continuum value;
- two G values fit any line, so curvature is untested;
- R₀(3) moved as much as R₀(4), so the effect sits mostly in the part common to both (lapse, rest normalization), not the shift.

This study takes both limits together. It also tests a forecast frozen from the existing straight line before the new point is run. The aim is the weak-field continuum value R₀₀(4) and the split of R into a λ-independent part and the shift part.

## Setup (frozen; measurement, knots and code as 80)

- **Knots.** 80's stage-2 knots (projected gradient about 2.5e-8), all four spacings. Measurement as 79/80: identical-matter t = 0 force (fields on minus off), light step, odd grids with midplane halves, product-rule velocity, u = 0.2, field box 16.2.
- **F (frozen forecast).** h = 0.15, d = 9.6, matter half-width 13.2 (80's C geometry), G = 0.0025: rest, mov4, mov3. Run first.
- **A (G × h grid).** d = 9.6, matter half-width 12.0 (79/80's A geometry). G = 0.005 and 0.0025 at h = 0.2, 0.15, 0.12, 0.1 (24 jobs). G = 0.01 is 80's stage-2 A data.
- **Single-knot baseline** at the weakest field: h = 0.15, G = 0.0025, s_rest and s_mov4.
- **Scores.**
  - R₀(λ) as 79/80. B = R₀(3) − R₀(4) (the shift part per unit λ); A = R₀(4) + 4B (the λ-independent part, R at λ = 0).
  - Per h: linear and quadratic fits in G over the three G; G → 0 values; curvature.
  - **Registered joint fit:** R₀(λ; h, G) = R₀₀ + a h² + b G + c G h² by least squares over the 12 points, for λ = 4 and 3 separately. λ*₀₀ = 4 + (R₀₀(4) − 1)/|R₀₀(4) − R₀₀(3)|.
  - Point-model gap: R₀(4) − γ²(Q² − 4J²)/Q₀² with each run's own in-well charges (80's reading).
- **Code.** `src/exgc81.py` (wraps `exgc80.force`), `src/run_exgc81.py`, `src/exgc81_summary.py`, `src/exgc81_recompute.py`.

## Predictions (written before any 81 number)

| | Quantity | Prediction | Basis |
|---|---|---|---|
| P1 | R₀(4), F (h = 0.15, G = 0.0025, box 13.2) | **1.004659 ± 0.0005** | the review's frozen straight-line forecast from 80's two G values; a miss means curvature in G |
| P1b | point-model gap, same run | **−0.002109 ± 0.0005** | the same, for the gap |
| P2 | R₀₀(4), joint fit | 1.000 ± 0.003 | 80's reading: the weak-field pair follows its lattice charges, whose excess vanishes as h² |
| P3 | λ*₀₀, joint fit | 4.00 ± 0.08 | as P2, with B ≈ 0.04 |
| P4 | dR₀(4)/dG (linear, per h) | −0.66 ± 0.15 at every h | 80's −0.658 at h = 0.15, d = 9.6 |
| P5 | B = R₀(3) − R₀(4) at every (h, G) | 0.040 ± 0.002 | 79/80: 0.039–0.041; 80: G-independent to 3e-4 |
| P6 | single ÷ pair F_grav, G = 0.0025 | within ±1e-3 | 79: ≤ 4e-4 |

**Alternatives.** If P2 fails low with a good fit (R₀₀(4) ≤ 0.997), the shortfall survives both limits and is not a finite-G effect. If P1 fails, the G dependence is curved, and the quadratic per-h G → 0 values are reported alongside the registered joint fit.

**Disclosure.** Seen: all of 75–80 and three reviews, including 80's G = 0.01 and 0.005 numbers at h = 0.15 (box 13.2) and 80's G = 0.01 numbers at all four h (box 12.0), which enter the joint fit. Not seen: anything at G = 0.0025, or G = 0.005 at h ≠ 0.15 or in box 12.0.

**Decision rule (reading).**
- P2 and P3 pass → the moving bound pair has GR's co-moving gravity at λ = 4 in the weak-field continuum limit; 79's 0.995 was a finite-G effect.
- P2 fails low with a good fit (residual < 0.001) → a shortfall survives both limits.
- A poor joint fit (residual > 0.001) → no limit is claimed; per-h G → 0 values are reported.

## Checks

- C1: field residuals below 1e-9.
- C2: pair F_grav at δt = 0.01 and 0.005 agree to 1e-4 relative.
- C3: matter SHA unchanged between on and off (asserted).
- C4: knots are 80's stage-2 files (SHA-checked on load).

## Recompute

`src/exgc81_recompute.py`: δt = 0.01 forces, antisymmetric pair force, joint fit by normal equations. Shared with the main path: records, kernel, state construction.

## Budget

Per job (from 80): about 0.05, 0.075, 0.15, 0.28 core-h at h = 0.2, 0.15, 0.12, 0.1. Grid 2 × 3 × 0.55 = 3.3; F 0.3; single 0.15. **About 3.8 core-h; cap 6.** h < 0.2 runs one job at a time (13.8 GB peak at h = 0.1).

## Not done

A second speed, compactness varied in a common external field (a Nordtvedt test), relaxed states.
