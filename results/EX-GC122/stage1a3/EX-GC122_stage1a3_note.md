# EX-GC122 Stage 1a3: result note

2026-12-06 | EXPLORATORY | Claude | CVM, our construction. Plan: `spec/EX-GC122_stage1a3_plan.md`, committed before the run. Ran on the cloud with 4 workers: **1.05 core-h** against a cap of 1.5.

## Result

**Desk check.** AJL's measure, 1/C(T) over unlabelled triangulations, and their action S = −k₀N₀ + k₃N₃ are the same as ours. So the k₀ offset found in 1a2 is not a difference of convention, and the per-vertex-weight idea is withdrawn. An independent code (Kommu, arXiv:1110.6875) reports a transition near 3.3, against AJL's about 6.6; this comes from a summary, not a verbatim reading. The location of the transition is therefore not a reliable benchmark across codes.

**Run.** At k₀ = 3.5 and 4.0 the extended phase looks qualitatively right: one main blob and a long stalk at the minimum slice size (stalk 36 and 15 slices at 16k; 49 at 8k). τ = 0.29–0.32, far from the transition. The 8k run already fits cos² to 4.0%. **But no run passes the stationarity gate.** The fitted widths of the two measurement halves differ by 20–65%, with the first half wider each time: secondary blobs are still merging into the main one. So G1 and G2 are **unresolved**, not failed.

| | Forecast | Measured (scorer / recompute) | |
|---|---|---|---|
| G1 | k₀ 3.5 and 4.0, 16k: cos² RMS < 5%, stalk ≥ 10 | RMS 8.6% / 7.9% and 10.8% / 11.2%; stalk 36 and 15 | **unresolved** (S fails) |
| G2 | k₀ 4, 8k–32k: width slope 0.34 ± 0.05, peak slope 0.66 ± 0.07 | 0.72 and 0.28 | **unresolved** (S fails at all three) |
| S | half-run widths within 10% | 3.5/16k: 11.1/8.8; 4/8k: 5.6/4.3; 4/16k: 18.6/9.2; 4/32k: 34.6/12.1 | **fail** |
| C1 | valid manifold | 0 failures | **pass** |

The recompute uses a different alignment, a grid fit, and τ taken from N₀. It reproduces τ exactly, gives RMS within 1.4 points, and shows the same half-run drift.

## Reading

The frozen readings assumed the stationarity gate would pass. It did not, so this run leaves the shape and scaling of the extended phase untested. Combined with 1a and 1a2, three things are now clear:
1. The engine's ensemble is right. It passed the exact detailed-balance gate, it never failed the manifold check, and its measure and action are AJL's.
2. Its phase structure is right: an extended phase with a blob and a stalk, then a jump to decoupled slices with τ ≈ 0.02.
3. The obstacle is **equilibration**. Separate blobs merge only over more than 10⁴ sweeps, and our runs of 3×10⁴ sweeps are too short for that. AJL used about 10⁶ sweeps (from a summary, not verified).

Our transition location differs from AJL's, as Kommu's does. That location is no longer used as a benchmark.

## Next step (suggested)

Run long equilibration on the PC at k₀ = 4. Use N₃ = 8k, 16k and 32k, with about 2×10⁵ sweeps each, discarding the first half, and keep the same frozen G1/G2 and gate. On the PC that is roughly 8k: 0.3 h, 16k: 0.7 h and 32k: 1.5 h per 10⁵ sweeps, so about 6 core-h in all. Optionally add a second seed per volume for a seed-to-seed check. The driver will not use maxtasksperchild, and it will write the ledger from the record files.
