# EX-GC80 — where does 79's shortfall come from? Knot preparation, finite size, box or field strength

2026-12-01 | EXPLORATORY | Claude | Planned at the PI's request (2026-12-01 20:21 UTC, "yes, go ahead and plan gc80"), after EX-GC79 and its Codex review (`review/EX-GC79_codex_review.md`). PI go-ahead 2026-12-01 20:47 UTC ("go ahead with the gc80 run"). **Cap 12 core-h** (expected about 7.5; up to about 11.5 if the stage rule asks for stage 3 at every spacing). Our construction; not LaViolette's Model G and not Chain Theory. The Skyrme knot is a reference matter model, not Model Gc.

## Why

79 found the moving knot pair's co-moving ratio R₀(4) falling steadily through 1 as the lattice is refined (1.0036, 0.9997, 0.9979, 0.9965), extrapolating (h²) to R∞(4) = 0.9944 and λ*∞ = 3.87. Its review agreed the trend is robust to leaving out a point or subtracting the single-knot force, but said the extrapolation has no bound on errors shared across spacings and should not yet be read as a fault in the shift coupling. It named the candidates:

1. **Knot preparation.** 79 built every rest knot with 300 optimizer iterations. The projected gradient grows 100-fold from h = 0.2 to 0.1, and the h = 0.1 knot's stress excess falls off its h² trend.
2. **Finite size / the moving-body benchmark.** R = 1 at λ = 4 is the point-source result; these are extended bodies at d = 9.6.
3. **The field box** (16.2, never varied) and **finite field strength** (G = 0.01).

This study tests each, with λ = 4 kept as the reference throughout (no new coupling is fitted).

## Setup (frozen; everything not listed is as in 79)

79's measurement is reused unchanged: identical-matter t = 0 force (fields on minus off), light step, odd grids with midplane halves, product-rule velocity, u = 0.2, λ = 4 and 3. The full-step cross-check is off (79's C5 passed to 3e-8). Single-knot jobs are dropped (79: ≤ 4e-4 of the pair).

- **A, knot tightening (all four spacings, d = 9.6, matter half-width 12.0, field 16.2).**
  - Stage 1: continue each 79 rest knot's L-BFGS optimizer from its saved state for 300 more iterations (cumulative 600). Stage 2: 600 more (cumulative 1200).
  - After each stage: the three pair jobs (rest, mov4, mov3). 79's numbers are stage 0, so old and new are paired at each h.
  - **Stage rule (registered):** where |R₀(4, stage 2) − R₀(4, stage 1)| > 5e-4, run stage 3 (1200 more, cumulative 2400) at that h. The final stage at each h is the last one run.
  - Recorded per knot and stage: E, E₂/E₄, flat Q/E, projected gradient, SHA.
  - The registered extrapolation is 79's (least-squares R₀ = R∞ + a h² over the four h), on the final-stage knots.
- **B, separations (h = 0.15, final-stage knot).** One matter box, half-width 13.2 (n = 177), field 16.2. d = 8.4, 9.6, 12.0 (whole numbers of 2h). Pair rest, mov4, mov3 at each d.
- **C, box and field strength (h = 0.15, final-stage knot, matter half-width 13.2).**
  - Field box 21.0 at d = 12.0 (rest, mov4, mov3), compared with B at d = 12.0.
  - G = 0.005 at d = 9.6 (rest, mov4, mov3), compared with B at d = 9.6.
- **Code.** `src/exgc80.py` (reuses `exgc79`), runner `src/run_exgc80.py` (resumable), `src/exgc80_summary.py`, `src/exgc80_recompute.py`.

## Predictions (written before any 80 number)

| | Quantity | Prediction | Basis |
|---|---|---|---|
| P1 | R₀(4, final) − R₀(4, 79) | +0.0007 ± 0.0007 at h = 0.1; within ±0.0007 at 0.2, 0.15, 0.12 | If the h = 0.1 knot's stress excess returns to its h² trend (0.0114 → about 0.016) and R₀(4) − 1 tracks stress excess at about 0.16 per unit (76's point model: 6.4% excess ↔ +1%), R₀(4) at h = 0.1 rises by about 0.0007; the coarser knots are nearly converged already |
| P2 | R∞(4), final knots | 0.995 ± 0.0015 | 79's 0.9944 plus the P1 shift at the fine end |
| P3 | λ*∞, final knots | 3.88 ± 0.06 | as P2 |
| P4 | R₀(4, d = 12.0) − R₀(4, d = 8.4), h = 0.15 | within ±0.0015 | no strong separation dependence (point-model R is d-independent) |
| P5 | R₀(4) change with field box 21.0 (d = 12.0) and with G = 0.005 (d = 9.6) | each within ±0.0005 | 79's matter-box check (1e-9); weak fields (κQ/4πd ≈ 1e-3) |
| P6 | rest F_grav ÷ Newton across the three separations | spread ≤ 0.01 | 79: 0.943–0.944 over d = 8–11.2 |

**Alternatives.**
- **H_prep** (the review's first candidate): tightening moves R∞(4) to within 0.002 of 1. Then P1–P3 fail upward.
- **H_size**: R₀(4) rises with separation by ≥ 0.002 from d = 8.4 to 12.0 (P4 fails upward). The reading R₀(4, d → ∞) from a fit a + b/d² is then reported.
- **H_box / H_field**: P5 fails.

**Disclosure.** Seen before this plan: all of 75–79 and both reviews. Not seen: any tightened knot, any force at d = 8.4 or 12.0 at h = 0.15, field box 21.0 or G = 0.005. One code check was run: the stage-0 knot loads with 79's SHA.

**Decision rule (reading).**
- R∞(4, final) within 0.002 of 1 → 79's shortfall was knot preparation; λ = 4 stands for the moving bound pair.
- R∞(4) stays ≤ 0.996 and P4 fails upward → finite size or the moving-body benchmark; the next step is a continuum calculation for extended moving sources, not a new λ.
- R∞(4) stays ≤ 0.996, P4 and P5 pass → the shortfall is robust within this matter model at this speed and orientation; the next step is attribution (lapse versus shift contributions, a second speed), per the review's recommendation 3.

## Checks

- C1. Final field residuals below 1e-9.
- C2. Pair F_grav at δt = 0.01 and 0.005 agree to 1e-4 relative (pair jobs only; no single-knot jobs in this study).
- C3. Matter SHA unchanged between on and off (asserted).
- C4. Each tightened knot's SHA chain (from_sha equals the previous stage's SHA); energy E non-increasing across stages.

## Recompute

`src/exgc80_recompute.py`: final-stage R₀ from δt = 0.01 forces with the antisymmetric pair force, a closed-form h² line, and the separation difference. Shared with the main path: the records, kernel and state construction.

## Budget (cloud, 4 cores, 15 GB; per-job costs from 79)

| part | core-h |
|---|---|
| A knots, stages 1–2 (900 iterations at 0.29, 0.73, 2.0, 4.1 s each) | 1.8 |
| A forces, stages 1–2 (2 × 12 pair jobs) | 3.4 |
| A stage 3 if triggered everywhere (knots 2.4, forces 1.7) | up to 4.1 |
| B (9 jobs) | 1.1 |
| C (6 jobs) | 1.2 |

About 7.5 core-h without stage 3, up to about 11.6 with it. **Cap 12.** Wall time 5–8 h. h = 0.1 force jobs run one at a time (13.8 GB peak in 79).

## Not done

A second speed, other orientations, lapse/shift attribution, relaxed (in-well) states.
