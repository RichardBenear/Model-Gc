# EX-GC123 note — prospective absolute-amplitude knot test at h = 0.12: PASSES

2026-12-06 | EXPLORATORY | Claude | Plan `spec/EX-GC123_plan.md` (commit 48b28eb). PI go-ahead 20:38 UTC, cap 1 core-h. Used 0.33 core-h (+ 0.05 development smoke test at h = 0.2, not recorded). **PI CLOSED 2026-12-06 22:35 UTC (Richard: "close gc123").** CVM, our construction. The Skyrme knot is a reference matter model, not Model Gc.

## Result

The absolute pull between two relaxed B = 1 knots at a spacing never used for a pair (h = 0.12) was forecast from one isolated knot's active and passive charges and the DK vacuum response, frozen and pushed (commit 6b10b60) before the pair runs. Every scored prediction passes.

| d | F measured | F_pred = (Q_p/Q_a) F_aa | F / F_pred | F / F_aa (active only) |
|---|---|---|---|---|
| 10.08 (primary) | 1.47478e-4 | 1.47826e-4 | **0.99765** (−0.235%) | 0.98369 (−1.63%) |
| 7.92 (secondary) | 2.39398e-4 | 2.39453e-4 | **0.99977** (−0.023%) | 0.98578 (−1.42%) |

- **P0 pass.** In the 7.2 box, Q_a equals GC96's 9.6-box value exactly and Q_p/Q_a = 0.986008 differs by 1.5e-7. FD check 1.6e-11, g-linearity 8e-13, δt change 2.5e-8.
- **P1 pass** (primary within 0.75%), **P2 pass** (active-only misses by 1.63%, outside 0.75%), **P3 pass** (secondary within 0.75%).
- **P4 pass.** δt change ≤ 6.1e-6, loose vs strict solve ≤ 5.3e-13. Overlap of isolated charges 1.5e-6 (d = 10.08) and 3.4e-3 relative (d = 7.92).
- F_l and F_u agree to 1e-7 relative (symmetric pair).

## Readings (not scored)

- The signed residual at d = 10.08 (−0.235%) matches GC96's −0.22% to −0.25% at h = 0.2 and 0.15 and the development run at h = 0.2 (−0.228%). It shrinks to −0.023% at d = 7.92. A small separation-dependent systematic of about 0.2% remains; it is not explained here and is inside the tolerance.
- Pull exponent between the two separations: −2.009.
- Peak memory 10.6 GB at n = 205 (one worker).

## Frozen interpretation applied

P1 and P2 (and P3) pass: the knot pair's absolute pull at a new spacing follows, with no fitted number, from the vacuum stiffness and the charges measured on one isolated knot. The GC95 passive correction is now prospective at h = 0.12 (it stays post hoc at h = 0.2, where it was found).

## Deviations

- Run in the cloud container (Linux, Python 3.13, numpy/scipy as recorded in each record), not on the PI's PC: the h = 0.12 knot file and GC94 kernels are only in the cloud container.
- A development smoke test of the whole pipeline at h = 0.2 (j = 25) ran before stage 0, in scratch; its outputs were not kept as records (F/F_pred 0.99772).

## Files

`src/exgc123.py` (stages), `src/exgc123_recompute.py` (separate path: raw rates → scores, agrees to 0), `EX-GC123_forecast.json` (frozen), `EX-GC123_scored.json`, `EX-GC123_recompute.json`, `records/`.
