# EX-GC122 Stage 1a4 — result note

2026-12-06 | EXPLORATORY | Claude | CVM, our construction. Plan `spec/EX-GC122_stage1a4_plan.md` (committed before the run). PI's PC, 5 workers, overnight. Compute **5.74 core-h** (summed job time) of a requested 12.

## Result

**With long runs, the engine produces the published extended phase.** At k₀ = 4, every volume shows a single cos² blob and a stalk of about 42–51 slices at the minimum size. The cos² RMS is 1.8% at 16k (3.6% at 8k, 3.3% at 32k), and the two seeds agree on the shape. The width scales as N₃^0.38 against a forecast of 1/3; the peak scales as N₃^0.75 against 2/3.

**As scored, both forecasts are unresolved.** The 16k seed-A run missed the stationarity gate narrowly: its two half-run widths differ by 11.3%, against a 10% limit. G1 uses that run directly and G2 includes it.

| | Forecast | Measured (scorer / recompute) | |
|---|---|---|---|
| G1 | k₀ 4, 16k (seed A): RMS < 5%, stalk ≥ 10 | RMS 1.76% / 1.9%, stalk 47 | **unresolved** (S fails, 11.3% vs 10%) |
| G2 | width slope 0.34 ± 0.05, peak slope 0.66 ± 0.07 (8k–32k, seed A) | 0.382 / 0.374 and 0.752 / 0.755 | **unresolved** (S fails at 16k) |
| S | half-run widths within 10% | 8k A 4.44/4.90 (9.8%), 16k A 5.35/5.99 (11.3%), 32k A 7.60/8.25 (8.2%) | **fail** (one run) |
| C1 | valid manifold | 0 failures in 5 runs | **pass** |
| R (reported) | seed A vs seed B | width 4.67/4.31 (8k), 5.67/5.47 (16k); RMS 3.6/3.1% and 1.8/1.8% | — |

**This is not the drift seen in 1a3.** In 1a3 every run's first half was wider, because blobs were still merging. Here the half-run differences have random sign: 16k A grows from the first half to the second (5.35 → 5.99), while 16k B shrinks (5.73 → 5.23). The seed-to-seed spread of the width is 4–8%. So a 10% half-to-half gate sits at the level of ordinary fluctuations for these run lengths, and the 16k miss reads as noise, not lack of equilibration. This is an interpretation. The registered gate stands and the scores are not changed.

**Read only post hoc, not scored:**
- If the gate had passed, G1 would pass by a wide margin.
- G2's width slope, 0.38, is inside its window. The peak slope, 0.75, is just outside it, with a forecast of 0.66 ± 0.07.
- Three volumes give limited lever arm, and the seed spread alone moves each width by several per cent.
- The peak may also carry a finite-size offset from the stalk floor, which is not subtracted.
- So the scaling is consistent with three-dimensional behaviour but not pinned down by these data.

## Deviations (disclosed)

- **N₃ = 32k stopped early.** It ended at 90k of its 100k measurement sweeps, because the driver's in-run stop charged wall time × 5 workers even after four jobs had finished: it stopped at 2.28 h wall while the jobs had actually used 5.74 core-h. The 32k record is the job's own 90k checkpoint, scored as recorded. It passed S, at 8.2%. The stop rule should sum busy jobs, as the 1a2 driver did.
- The scorer, `src/exgc122t_score.py`, was written after the run. It uses the frozen 1a3 functions (`summarise`, `stationary`) unchanged.
- The recompute, `src/exgc122t_recompute.py`, uses a different alignment, a grid fit, and τ taken from N₀. It reproduces every verdict; slopes are 0.374 and 0.755.

## What 1a–1a4 establish about the engine

- **The ensemble is correct.** The exact detailed-balance gate passes, the manifold checks never failed, and the measure and action are AJL's.
- **The phase structure is correct.** There is an extended phase with a blob and a stalk, and a jump to decoupled slices with τ ≈ 0.02.
- **The transition location is code-dependent.** Ours is at 5.34. AJL report 6.64; Kommu, read from a summary, reports about 3.3.
- **Equilibration needs about 10⁵ sweeps.** With that, the extended phase is a clean cos² blob at k₀ = 4. Its width scaling is near N₃^(1/3), but not yet measured precisely.

## Next

- **Stage 1b, the propagator-coupled test particle, can be planned at k₀ = 4.** It should use the same run length, about 10⁵ sweeps, and two seeds.
- **The scaling question can be settled later if needed:** five volumes from 8k to 64k with two seeds each, about 15 core-h on the PC.
- **A gating lesson for future plans:** set stationarity gates from the seed-to-seed spread rather than a fixed 10%.
