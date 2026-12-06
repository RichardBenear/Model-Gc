# EX-GC122 Stage 1a2 plan: re-benchmark the 2+1 CDT engine at the published settings

2026-12-06 | EXPLORATORY | Claude | Richard: "go ahead with the next test setup. you can use 8 cores on my PC. Stay under 13 GB of RAM." (01:47 UTC). CVM, our construction. Runs on the PI's PC, 8 workers. Requested cap **12 core-h**, in-run stop at 11.5 (summed job time). Engine unchanged from Stage 1a (`src/exgc122_nb.py`, C2 passed). Stage 1a note: `results/EX-GC122/EX-GC122_stage1a_note.md`.

## Why

Stage 1a's engine passed its validity gates but missed every literature forecast. The likely causes are all in the set-up, not the moves:
- T = 32 was too short for the k₀ = 3 blobs;
- runs were not stationary;
- the transition value was misquoted;
- a fourth, found while writing this plan: every 1a run **started from a configuration grown by (2,6) moves**, which is rich in (3,1) tetrahedra and poor in (2,2). The transition is first order with hysteresis (AJL), so a start that already looks "decoupled" can pull the apparent transition down. That would explain a jump at 5.25 against the published 6.64.

This run uses AJL's own settings (hep-th/0011276, hep-lat/0011055) and brackets the transition from both sides.

## Set-up

- T = 64, ε = 0.002, the same numba engine and moves.
- **Two starts.**
  - *Extended start:* grow a seeded blob, then thermalise 2,000 sweeps at k₀ = 3 (deep in the extended phase).
  - *Decoupled start:* the same, but at k₀ = 8.
  - Then switch to the target k₀: 3,000 sweeps with k₃ tuning, 5,000 frozen, then 20,000 measurement sweeps, recording every 10th (2,000 samples).
- **Jobs.**
  - Transition scan, N₃ = 16,000: k₀ = 5.0, 5.5, 6.0, 6.25, 6.5, 6.75, 7.0, from both starts (14 jobs).
  - Profile and scaling, k₀ = 5.0, extended start: N₃ = 8,000, 32,000, 64,000. The 16,000 point is the scan's extended-start k₀ = 5.0 job.
- **Order parameter.** τ = N₂₂/N₃ = 1 − 2N₃₁/N₃ (AJL's), with N₃₁ = Σ_t N₂(t).
- **Profile and fit.** Identical to Stage 1a: samples with |N₃ − N̄₃| ≤ 2%, circular-mean alignment, cos² fit over slices above 5% of peak.

## Frozen forecasts (AJL)

| | Forecast | Source |
|---|---|---|
| H1 | **Transition near the published value.** For each start, ⟨τ⟩(k₀) crosses 0.10 (linear interpolation between scan points) at k₀ between 6.2 and 7.0 | AJL k₀꜀ ≈ 6.64 at T = 64, N₃ = 16,000 |
| H2 | **First order.** The extended start's crossing lies at a higher k₀ than (or equal to) the decoupled start's, and at some scan point the two starts' ⟨τ⟩ differ by more than 0.05 | AJL: first order, hysteresis |
| H3 | **Extended universe fits in T.** At k₀ = 5, N₃ = 16,000: cos² RMS < 5% of the peak, and at least 10 slices have mean N₂ below 5% of the peak (a stalk) | AJL Fig. 2: "well-defined linear extension" |
| H4 | **Scaling at k₀ = 5** over N₃ = 8k, 16k, 32k, 64k: width exponent 0.34 ± 0.05, peak exponent 0.66 ± 0.07 | AJL α = 0.34 ± 0.02; volume scaling N₃^(2/3) |
| H5 | **Decoupled phase at k₀ = 7.0.** ⟨τ⟩ < 0.03 from both starts | AJL: minimal number of (2,2) tetrahedra |
| C1 | Valid manifold: neighbour-table check and full check_manifold every 10⁷ moves and at the end | gate |
| S | **Stationarity (gate for H3, H4).** For each k₀ = 5 profile run, the fitted w from the two halves of the measurement agree within 10% | gate |

If C1 fails, everything is unresolved. If S fails for a run, H3/H4 using that run are unresolved. The scaling forecasts in H4 were read from a summary of the papers, not verbatim text. H1–H2 are separate from them.

## Reading

- **H1, H2, H5 pass.** The engine reproduces the published transition. Stage 1a's 5.25 was a start-state (hysteresis) artefact. Stage 1b (propagator-coupled particle) can be planned.
- **H1 fails, with both starts agreeing on a lower value.** It is a real difference from AJL in normalisation or moves. Compare the move set with AJL's five moves and the k₀ convention before any physics use.
- **H3/H4 fail with S passing.** The extended phase differs from AJL in shape. This matters for Stage 1b, which uses volume fluctuations to calibrate G_eff.

## Budget and resources

- PC: Windows, 8 workers, numba. Memory use is about 0.2 GB per worker at 64k, so well under 13 GB.
- About 1.0×10¹⁰ moves in total. On the cloud this would be about 7 core-h at 4×10⁵ moves/s per core. The PC speed will be measured first (expect slower). Request **12 core-h**. The driver stops at 11.5 core-h of summed job time, longest jobs first.
- The 64k job dominates the wall time: about 80 minutes on the cloud estimate, possibly 2–3 hours on the PC.

## What this cannot show

As with Stage 1a: nothing about matter or the CVM. It only says whether the engine reproduces the published pure-gravity results.
