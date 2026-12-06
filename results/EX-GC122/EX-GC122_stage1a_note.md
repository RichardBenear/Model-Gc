# EX-GC122 Stage 1a — result note

2026-12-06 | EXPLORATORY | Claude | CVM, our construction (the engine itself is standard 2+1 CDT). Plan `spec/EX-GC122_stage1_plan.md`; pre-run note `spec/EX-GC122_stage1a_prerun.md` (committed before the gate of record and production). Compute about 1.45 core-h (upper bound) of the 2 core-h cap; no in-run stop.

## Result in one paragraph

The engine is valid: both gates pass (C1 manifold checks never failed; C2 detailed balance passes on the production engine). But **all four literature forecasts fail as scored.** The engine shows the right qualitative physics: an extended phase with a single blob and a stalk, and a jump to a decoupled phase of uncorrelated, spiky slices with almost no (2,2) tetrahedra. It does not reproduce the forecast numbers. Most of the miss traces to two choices of mine, not to the moves. First, T = 32 slices is too short: at k₀ = 3 the blob is 29–37 slices wide, so it wraps the periodic time and the 16,000 profile has no stalk. Second, 2×10⁴ sweeps is not stationary at k₀ = 3, since the fitted width falls by 20–25% between the two halves of the measurement. Checking the papers after the run (frozen reading: "check against the papers") also shows that the forecast value I quoted from memory was wrong. AJL report k₀꜀ ≈ **6.64**, not 6.24. They measured it at T = 64 with N₃ = 16,000 and 64,000, choosing T so that the blob fits. Our jump sits at about 5.25, at N₃ = 8,000 and T = 32.

## Scores (frozen rules, `src/exgc122_score.py`)

| | Forecast | Measured | |
|---|---|---|---|
| C1 | valid manifold throughout | 0 failures in 161 full checks plus every gate chain | **pass** |
| C2 | detailed balance (gate of record, numba engine, 8×10⁷ moves) | χ²/bound: (2,6)/(6,2) 131/182, (2,3)/(3,2) 146/202, flux 114/343 | **pass** |
| F1 | k₀꜀ ∈ [5.5, 7.0] with extended→decoupled across it | biggest N₀/N₃ jump between 5.0 and 5.5 (0.210 → 0.245), so k₀꜀ = 5.25; the point above is not F4-decoupled | **fail** |
| F2 | cos² RMS < 5% at k₀ = 3 and 5 | 8.8% (k₀ 3) and 5.07% (k₀ 5) | **fail** |
| F3 | w ∝ N̄₃^0.33±0.05, A ∝ N̄₃^0.67±0.07 | slopes 0.59 and 0.50 | **fail** |
| F4 | k₀ = 7.5 not cos²: RMS > 15% or > half the slices minimal | RMS 10.0%, minimal fraction 0.13 | **fail** |

Recompute (`src/exgc122_recompute.py`: other alignment, grid fit, raw recount) agrees on every verdict. N₀/N₃ and the minimal-slice fractions agree exactly; F3 slopes 0.59 / 0.50. The high-k₀ fits differ because those profiles are a single spike with no cos² shape.

## What the runs show

| k₀, N̄₃ | N₂₂/N₃ * | fitted w (halves) | profile |
|---|---|---|---|
| 3, 4,000 | 0.34 | 5.2 (6.3 / 4.4) | blob + stalk, RMS 5.7% |
| 3, 8,000 | 0.35 | 9.4 (10.7 / 8.2) | blob with a shoulder; stalk ~6 slices |
| 3, 16,000 | 0.35 | 11.7 (12.9 / 10.5) | fills all 32 slices, no stalk |
| 5, 8,000 | 0.19 | 3.4 (2.9 / 3.8) | clean narrow blob, RMS 5.07% |
| 5.5, 8,000 | 0.05 | — | broad, ragged |
| 6.0–7.5, 8,000 | 0.02–0.03 | — | one or two giant slices next to small ones; (2,3) acceptance 0.2–0.3% |

\* N₂₂/N₃ = 1 − 4(N₀ − 2T)/N₃, the order parameter AJL use (their identity N₀ = 2T + (N₃ − N₂₂)/4).

- **The phase structure matches AJL qualitatively.** For k₀ > k₀꜀ they report only a minimal number of (2,2) tetrahedra, and slices that "can change from essentially zero to a macroscopic size in a single time-step". That is exactly the spiky profile here. My F4 criterion (more than half the slices minimal) described this phase wrongly, and the frozen reading for "F4 alone fails" applies to it: a misclassified phase.
- **The transition is sharp in N₂₂/N₃** (0.19 → 0.05 → 0.03 over k₀ = 5.0 → 6.0), but sits about 1.4 lower than AJL's 6.64. The volume and T differ from theirs, and AJL say the location depends weakly on T. Whether the rest is a finite-size effect or a normalisation difference in k₀ is open.
- **k₀ = 3 is not a clean test at T = 32.** The blob width w ≈ 9–12 means a cos² extent of πw ≈ 29–37 slices, at or beyond T. The halves are not stationary, and F3's slopes are distorted by the wrap at 16,000 (no stalk). k₀ = 5, whose blob is narrow, misses F2 only narrowly (5.07% against 5%).
- Autocorrelation of N₀: 1–60 samples of 10 sweeps; the longest is at k₀ = 5–5.5.

## Deviations and fixes (all disclosed)

- **Engine.** The production engine is numba (the plan named it). The Python engine is kept as the reference, and C2 was run on both.
- **C2 gate size.** The plan's C2 gate at 10⁷ moves narrowly failed on the reference engine (144.6 against a bound of 139.7). A rerun 8× longer passed. The gate of record was the 8×10⁷-move version, set in the pre-run note before it ran.
- **Sweeps and checks.** I raised thermalisation from the plan's ~10³ sweeps to 5,000 + 15,000, from a seeded-blob start, and ran C1 every 10⁷ moves instead of every 10⁵. Both changes are in the pre-run note.
- **Scorer crash, fixed after the run.** The scorer crashed when a half-run profile had fewer than 4 slices above 5% of its peak (k₀ = 7.0, first half). It now records such a profile as "no cos² fit" (RMS = ∞). This affects only the reported, unscored half-fits.
- **Wrong forecast value.** The forecast value 6.24 was quoted from memory and is wrong (AJL: 6.64). F1's window [5.5, 7.0] contains both values, so the verdict does not depend on it.

## Reading (frozen) and next step

Frozen reading for "F1–F3 fail with C1 and C2 passing": either the implementation differs from the literature, or the cited values were misremembered. Check against the papers before any physics use. Both turned out to be partly true. The value was misremembered, and the run settings (T, sweeps) differ from AJL's: they used T = 64 and chose T so the universe fits, with N₃ up to 64,000. The moves and the ensemble pass the exact detailed-balance gate.

The engine is valid, but it has not been shown to reproduce published numbers. Before Stage 1b, the natural fix is a re-benchmark at AJL's own settings:
- T = 64;
- N₃ = 16,000 and 64,000;
- k₀ = 5 for the profile and scaling;
- a k₀ scan around 6–7 using N₂₂/N₃;
- 10⁵ sweeps or more.

That run needs roughly 10 core-h or more (one 64,000 job at 10⁵ sweeps is about 2 core-h on its own), so it belongs on the PI's PC. It needs its own go-ahead.

Sources: AJL, "Non-perturbative 3d Lorentzian quantum gravity", [hep-th/0011276](https://arxiv.org/abs/hep-th/0011276); "Computer simulations of 3d Lorentzian quantum gravity", [hep-lat/0011055](https://arxiv.org/abs/hep-lat/0011055). Some details (sweep counts, exponents) were read from summaries only and still need checking against the full texts.
