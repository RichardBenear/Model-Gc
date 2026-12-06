# EX-GC123 plan — prospective absolute-amplitude test: does a knot pair's pull follow from separately measured active and passive charges at a new lattice spacing?

2026-12-06 | EXPLORATORY | Claude | Planned at the PI's request (2026-12-06 20:12 UTC: "Let's do the optional test before trying to publish"), following Codex's review of the CVM paper draft, which named this as the next decisive test. **PI go-ahead 2026-12-06 20:38 UTC, cap 1 core-h. Run done: all scored predictions pass (`results/EX-GC123/EX-GC123_note.md`). PI CLOSED 2026-12-06 22:35 UTC.** CVM, our construction. The Skyrme knot is a reference matter model, not Model Gc.

## Why this study

The CVM paper reports three static forecasts:
- GC92: planar defects, prospective, passed.
- GC95: two identical knots. The frozen amplitude forecast **missed by 4.4%**. A correction found afterwards (passive charge Q_p = 0.9575 Q_a at h = 0.2) brings the pull to 0.996–0.999 at d ≥ 8.
- GC96: the force *ratio* of two different knots, forecast prospectively, matched to 0.017%. A ratio cancels the common amplitude, so the **absolute** amplitude with the passive correction has never been forecast before the data.

This study freezes an absolute pull forecast from single-body quantities only, at a lattice spacing never used for a pair (h = 0.12), and then measures the pull. If it passes, the paper can state that the knot pair's absolute pull was predicted prospectively, not only explained after the fact. If it fails, the paper says so.

## Forecast (frozen before any pair run)

For a pair of relaxed B = 1 knots at h = 0.12, axis separation d:

**F_pred(d) = (Q_p / Q_a) × F_aa(d)**

- **F_aa(d)** is GC95's active–active forecast, computed exactly as in `exgc96.pair_job`:
  - isolated actual-strength charges Q_k = q (1 + n), with n from each knot's own field solve;
  - GC95's Green function (DK column, K_tr, Bessel lattice Poisson table extended to cover the pair box);
  - ε = h / (K_tr κ₀) with κ₀ = 4π × 0.01 (GC95's declared rule, now evaluated at h = 0.12);
  - the five-point stencil in d.
- **Q_p / Q_a** is the knot's passive-to-active ratio measured on the isolated knot with GC96's method (imposed gradient ±g, RK4 ±δt momentum rate). GC96's record gives 0.98601 at h = 0.12 in the 9.6 box. It is re-measured in the exact box used for the pair (stage 0 below).
- **Active-only alternative:** F_aa(d) itself, which would predict a pull about 1.4% higher.

The forecast file (`results/EX-GC123/EX-GC123_forecast.json`) is committed and pushed before stage 1 starts. Its commit hash is recorded in the note.

## Geometry (frozen)

- Body: 80's tightened relaxed rest knot at h = 0.12 (`local_raw/EX-GC80/rest_B1_h0.12_L7.2_s2.npy`, SHA checked against `results/EX-GC80/knot_h0.12_s2.json`), in its own **7.2** half-width box (n₁ = 121), not GC96's 9.6 padding. This keeps the pair box within memory (see Budget). Padding only adds vacuum sites, so the charges should be unchanged; stage 0 checks this.
- Pair box: cubic, half-width j h + 7.2, knots centred at ∓ j h on the y axis, product ansatz (as GC96).
- **Primary:** j = 42, d = 10.08 (n = 205).
- **Secondary:** j = 33, d = 7.92 (n = 187).
- Coupling: 75's weights; `accel75` and `dens75` stencils; κ₀ and the DK column from GC95's frozen calibration.
- Measured pull: F = fields-on minus fields-off rate of P_y in the lower half-box (midplane weight ½), δt = 0.005 (0.01 as a check), solve tolerances 1e-12 / 1e-10. By symmetry F_l = F_u; both are recorded.

## Stages

- **Stage 0 (cheap, before the freeze):** in the 7.2 box,
  - Q_a (FD-checked as in GC96) and Q_p (g = ±1e-4 at δt = 0.005, 0.0025; g = ±5e-5);
  - compare with GC96's 9.6-box record for h = 0.12 relaxed;
  - compute F_aa(d) for both separations; write and commit the forecast.
- **Stage 1:** the two pair runs, one worker at a time.

## Predictions (scored)

| | Quantity | Prediction | Role |
|---|---|---|---|
| P0 | stage-0 checks: Q_a FD ≤ 1e-6; Q_p g-linear ≤ 1e-6, δt-stable ≤ 1e-5; 7.2-box Q_a and Q_p/Q_a within 1e-4 of GC96's 9.6-box record | holds | charges sound and box-independent |
| **P1** | **primary (d = 10.08):** \|F / F_pred − 1\| ≤ 0.75% | holds | absolute pull predicted from single-body charges |
| **P2** | **discrimination (d = 10.08):** \|F / F_aa − 1\| > 0.75% | holds | the active-only forecast is ruled out by the same data, so P1 is not passed by default |
| P3 | secondary (d = 7.92): \|F / F_pred − 1\| ≤ 0.75% | holds | same at a second separation |
| P4 | run checks: δt 0.01 vs 0.005 and loose vs strict solve change F by ≤ 0.05%; isolated-charge overlap small (as GC96) | holds | numerics |

**Why 0.75%:** post hoc evidence only, stated here so that the bound is fixed before the data. GC95's passive-corrected relaxed pairs gave 0.9956–0.9993 at d ≥ 8 (worst 0.44%). GC96's absolute pulls sat 0.22–0.25% below (Q_p/Q_a) × F_aa at both h = 0.2 and 0.15. The bound covers those with margin and is about half the 1.4% active/passive gap at h = 0.12.

**Unresolved** if F/F_aa lies where both the forecast and the active-only alternative fall within 0.75% (F/F_aa between about 0.9925 and 0.9934), or if a P4 check fails.

**Readings (not scored):**
- The signed residual F/F_pred − 1 at both d, beside GC96's −0.22% to −0.25% at h = 0.2 and 0.15.
- The pull exponent between the two separations.
- Q_p/Q_a at h = 0.12 beside GC96's h² trend.

## Frozen interpretation

- **P1 and P2 pass (P3 pass):** the knot pair's absolute pull at a new spacing follows, with no fitted number, from the vacuum stiffness and charges measured on one isolated knot. The paper's GC95 passive correction becomes a prospective result at h = 0.12 (still post hoc at h = 0.2, where it was found). The paper's knot section and abstract are updated to say so.
- **P1 fails, P2 passes:** the passive correction does not carry the absolute amplitude to a new spacing. The paper reports that miss next to GC95's, and the absolute knot amplitude stays an open problem.
- **P2 fails:** the active-only forecast also lies within tolerance, so this spacing cannot tell the two apart. The result is reported as non-discriminating, not as a pass.
- **P0 fails:** stop before the freeze and report. A new box choice would be a new plan.

## Budget

- Memory:
  - GC96 jobs at n ≈ 193–195 peaked at about 7.5–9 GB.
  - Scaled by n³, the primary box (n = 205) needs about 9–11 GB and the secondary (n = 187) about 7–8 GB.
  - Jobs run **one at a time**. The driver checks resident memory after building the pair state and stops the job above 12 GB.
  - A 9.6 padding (n = 245, about 15–18 GB) would exceed the PC's 13 GB limit, hence the 7.2 box.
- Time:
  - GC96 pairs took 179 cpu-s at n = 147 and 421 cpu-s at n = 195.
  - So expect about 0.15 core-h for the primary and 0.1 core-h for the secondary.
  - Stage 0 takes about 0.05 core-h.
  - Total about 0.3 core-h, or 0.5 with GC84's slowdown factor under load.
- **Cap requested: 1 core-h**, in-run stop at 0.9.
- Where: the PI's PC (1 worker, under 13 GB) or the cloud container (15 GB, 1 worker).

## Limits

- One spacing and one preparation (relaxed knots). The h → 0 limit is not tested here.
- Static, t = 0 forces; 75's coupling weights; the lattice momentum of `dens75`.
- The tolerance comes from post hoc spreads in GC95/GC96, so this is a 0.75%-level test, not a test of the 0.2% systematic seen in GC96.
