# EX-GC122 Stage 1a2: result note

2026-12-06 | EXPLORATORY | Claude | CVM, our construction. Plan: `spec/EX-GC122_stage1a2_plan.md`, committed before the run. The run used the PI's PC with 8 workers, started 18:54 local and finished 20:07. Summed job time was **6.16 core-h**, against an estimate of 3.69 and a cap of 12; per-job `wall_s` is in the records.

## Result

**The transition sits at k₀ ≈ 5.34 from both starts, with no hysteresis.** That is about 1.3 below the published 6.64, at AJL's own T = 64 and N₃ = 16,000. My hypothesis from the plan, that Stage 1a's low value was an artefact of the start state, was wrong. The low transition is a real property of this engine as normalised. The decoupled phase matches AJL (H5). The extended-phase shape and scaling tests do not pass: at k₀ = 5 this engine is only 0.35 below its own transition, and the runs there are near-critical, multi-blob and not stationary.

| | Forecast | Measured (scorer / recompute) | |
|---|---|---|---|
| H1 | τ = N₂₂/N₃ crosses 0.10 at k₀ ∈ [6.2, 7.0], both starts | 5.359 (ext), 5.319 (dec) / same | **fail** |
| H2 | first order: ext crossing ≥ dec, and the starts' τ differ by > 0.05 somewhere | order holds; max difference 0.016 (at k₀ 5.5) | **fail** |
| H3 | k₀ 5, 16k: cos² RMS < 5%, stalk ≥ 10 slices | RMS 19.4% / 17.4%; stalk 2; two humps | **fail** (S passed) |
| H4 | width slope 0.34 ± 0.05, peak 0.66 ± 0.07 over 8k–64k | 0.69 / 0.58 and 0.56 / 0.57 | **unresolved**: S fails at 8k, 32k, 64k |
| H5 | τ < 0.03 at k₀ = 7 from both starts | 0.0216, 0.0215 | **pass** |
| C1 | valid manifold throughout | 0 failures, 17 runs | **pass** |

τ(k₀) at N₃ = 16,000:

| k₀ | 5.0 | 5.5 | 6.0 | 6.25 | 6.5 | 6.75 | 7.0 |
|---|---|---|---|---|---|---|---|
| ext | 0.193 | 0.064 | 0.028 | 0.025 | 0.024 | 0.022 | 0.022 |
| dec | 0.192 | 0.048 | 0.028 | 0.025 | 0.023 | 0.022 | 0.022 |

The recompute (`src/exgc122r_recompute.py`) takes τ from N₀ through the identity N₂₂ = N₃ − 4(N₀ − 2T), not from the slice sums. It also uses a different alignment and a grid fit. τ and both crossings agree to the 4th decimal. The H3 and H4 fits differ in detail but give the same verdicts.

## Reading

Frozen reading for H1 failing with the two starts agreeing: *a real difference from AJL in normalisation or moves; compare the move set with AJL's five moves and the k₀ convention before any physics use.*

- **Moves.** Ours are the same five as AJL's: diagonal flip (4,4); (2,6)/(6,2); (2,3)/(3,2). The exact detailed-balance gate (C2) shows the chain samples e^(−S) over the triangulations it reaches.
- **A constant shift of k₀ by about 1.3 looks like the simplest description of everything seen so far:**
  - At k₀ = 5 our system sits as close to the transition as AJL's would at about 6.3. That would explain the multi-blob, slowly mixing profiles.
  - In Stage 1a, k₀ = 3 gave the wide blobs, which fits being about 4.3 in AJL's units.
  - A constant k₀ shift is the same as an extra weight e^(1.3) per vertex. That can come from a different measure convention, such as a vertex-dependent symmetry factor or labelling. It can also come from a different definition of the k₀ term, for example one built on links rather than vertices.
  - This is an interpretation, not a test.
- **Not yet checked.** I have not read AJL's measure and action conventions verbatim. Earlier I relied on a summary of the papers. That check is a desk task.

## Deviations (disclosed)

- **The driver hung on Windows.** Its multiprocessing pool, with maxtasksperchild = 1, delivered only 12 of the 17 results back to the driver, although all 17 jobs finished and wrote complete records. As a result `ledger.json` was never written. Core-hours here are summed from each record's `wall_s`. The hung driver was stopped after the run. Future PC drivers should not use maxtasksperchild = 1 and should write the ledger from the record files.
- **Compute.** The run used 6.16 core-h against the 3.69 speed-test estimate. The estimate came from a single-job benchmark, and parallel jobs on the PC ran about 1.7× slower, which is the same lesson as GC84. The run stayed under the 12 core-h cap.

## Next step (suggested, not started)

1. **Desk check:** read AJL's measure and action conventions verbatim (hep-th/0011276 §2–3) and see whether a per-vertex factor accounts for a shift of about 1.3.
2. **Short test, about 1 core-h:** at T = 64, N₃ = 16,000, run k₀ = 3.5 and 4.0, which would correspond to AJL's 5. A single cos² blob with a stalk there would confirm the shift empirically. The scaling test H4 would then be redone at that k₀.

Stage 1b should wait for this, because it calibrates G_eff from fluctuations of the extended phase.
