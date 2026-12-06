# EX-GC122 Stage 1a4 plan: long equilibration of the extended phase at k0 = 4 (PC, overnight)

2026-12-06 | EXPLORATORY | Claude | Richard: "yes, go ahead. it can run overnight" (04:03 UTC), replying to the 1a3 suggestion (k0 = 4, N3 8k/16k/32k, about 2×10⁵ sweeps, about 6 core-h). CVM, our construction. PI's PC, at most 8 workers, under 13 GB. Requested cap **12 core-h**, in-run stop 11.5. Engine unchanged (`src/exgc122_nb.py`).

## Why

1a3 showed the blob-and-stalk extended phase at k0 = 3.5–4. But no run was stationary: secondary blobs were still merging after 3×10⁴ sweeps. This run is about 7× longer, discards its first half, and adds a second seed at 8k and 16k as a seed-to-seed check.

## Set-up

- T = 64, ε = 0.002, k0 = 4.0, extended start as in 1a2/1a3 (seeded blob, 2,000 sweeps at k0 = 3 with k3 tuning).
- At k0 = 4: 5,000 tuning sweeps, then 95,000 frozen thermalisation sweeps, then 100,000 measurement sweeps, recording every 20th (5,000 samples).
- Jobs: N3 = 8k, 16k, 32k (seed A), plus 8k and 16k (seed B). Five jobs in total, about 2.2×10¹⁰ moves. Measured PC speed under parallel load is about 4.4×10⁵ moves/s per core, which gives about 10 core-h. The wall time is set by the 32k job, about 4 hours.
- Each job writes a checkpoint record every 10,000 measurement sweeps. The driver writes the ledger from the record files, and it no longer uses maxtasksperchild (the 1a2 Windows hang).

## Frozen forecasts (same rules as 1a3; fits as in 1a/1a2)

| | Forecast |
|---|---|
| G1 | k0 = 4, 16k (seed A): cos² RMS < 5% of peak, and ≥ 10 slices below 5% of peak |
| G2 | k0 = 4, seed A over 8k/16k/32k: width slope 0.34 ± 0.05, peak slope 0.66 ± 0.07 |
| S | Gate: for each run, widths fitted to the two halves of the measurement agree within 10%; if S fails, forecasts using that run are unresolved |
| R | Reported, not scored: seed A vs B width and peak at 8k and 16k |
| C1 | Gate: valid manifold throughout |

## Reading

- **G1 and G2 pass with S.** The engine reproduces the published extended phase: a de Sitter-like blob with N3^(1/3) scaling. Stage 1b can be planned at k0 = 4.
- **S passes, G1 or G2 fails.** The extended phase differs from the literature in shape or scaling. Compare the scaling with Cooperman & Miller's fitted cos² profiles before Stage 1b.
- **S fails again.** Equilibration needs either a different move mix (more (4,4) and (2,3) moves) or a parallel-tempering scheme. That is an engineering step before any physics use.
