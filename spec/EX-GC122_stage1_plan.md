# EX-GC122 Stage 1 plan — a 2+1 D causal-triangulation engine and its literature benchmarks

2026-12-06 | EXPLORATORY | Claude | Richard chose "Both, paper first" (decision card, 00:49 UTC): white paper v0.8 first, then this plan. **The run needs a separate go-ahead.** Requested cap: default 2 core-h, in-run stop at 1.9. CVM, our construction. Design: `spec/EX-GC122_design.md`.

## Why Stage 1 is split

The design's Stage 1 asked a Regge-weighted control to show deficit = 8πGM around a massive worldline. Working the details out changed the order:
- In causal dynamical triangulations (CDT) every edge has a fixed length, so a worldline running along timelike edges has a fixed length. A term M × (worldline length) is then a constant and couples to nothing.
- A particle must instead feel the geometry through its propagator: a sum over paths weighted e^(−M·length), whose shortest paths depend on the local connectivity. That is real design work, and it is exactly the matter–geometry coupling Stage 2 needs.

So Stage 1 is now:
- **Stage 1a (this plan):** build the 2+1 engine and reproduce published pure-gravity results, with forecasts frozen from the literature.
- **Stage 1b (separate plan, after 1a):** a heavy test particle coupled through its propagator. The forecast is ⟨deficit⟩ around it against 8πG_eff M, with G_eff calibrated from the volume-profile fluctuations, not assumed from k₀.

## Stage 1a set-up

- **Configurations.** 2+1 D CDT, following Ambjørn–Jurkiewicz–Loll (2000–2001). Spatial slices are triangulated 2-spheres at integer times t = 0 … T−1, with periodic time. Each slab [t, t+1] is filled with (3,1), (1,3) and (2,2) tetrahedra. Equilateral after Wick rotation (α = 1).
- **Action.** S = −k₀ N₀ + k₃ N₃, at fixed total volume through a quadratic term ε(N₃ − N̄₃)² (ε = 0.0005 … 0.005, tuned for acceptance; reported). Only configurations with N₃ = N̄₃ ± 2% are measured.
- **Moves.** (2,6) and (6,2), (2,3) and (3,2), and (4,4), with the standard causal restrictions. Detailed balance is checked by exact enumeration on a tiny system (C2).
- **Engine.** Python with numba kernels for the moves. Configurations are stored as tetrahedron–neighbour tables, rebuilt into vertex and edge links for the checks.
- **Observables.**
  - The spatial volume profile N₂(t), the number of spatial triangles in slice t, aligned at its centre of volume.
  - N₀/N₃.
  - Acceptance rates and autocorrelation times.

## Frozen forecasts (from the literature, before any run)

| | Forecast | Source |
|---|---|---|
| F1 | A first-order transition in k₀ at fixed N̄₃. N₀/N₃ jumps, and the profile changes from extended to decoupled slices, at **k₀꜀ between 5.5 and 7.0** for N̄₃ = 8,000–16,000 (literature about 6.24) | Ambjørn, Jurkiewicz & Loll 2001 |
| F2 | In the extended phase (k₀ = 3 and 5), ⟨N₂(t)⟩ fits A cos²((t − t₀)/w) with RMS residual < 5% of the peak, over slices where N₂ > 5% of the peak (a Euclidean de Sitter 3-sphere) | same |
| F3 | Finite-size scaling at k₀ = 3, over N̄₃ = 4,000, 8,000, 16,000: width w ∝ N̄₃^(1/3) (exponent 0.33 ± 0.05) and peak ∝ N̄₃^(2/3) (0.67 ± 0.07) | same; extended phase is 3-dimensional |
| F4 | Above the transition (k₀ = 7.5) the profile is not cos²: either RMS > 15%, or more than half the slices sit at the minimum size | same |
| C1 | Every measured configuration is a valid simplicial 3-manifold: each slice an S², N₂ = 2N₃ exactly, N₀ − N₁ + N₂ − N₃ = 0, and every edge's link a circle (checked every 10⁵ moves) | gate |
| C2 | On a T = 3, smallest-sphere system, move frequencies match exact detailed balance to 2σ over 10⁷ moves | gate |

If C1 or C2 fails, F1–F4 are reported as unresolved.

## Reading

- **All pass.** The engine reproduces published 2+1 CDT. Stage 1b (propagator-coupled test particle) gets its own plan.
- **F1–F3 fail with C1 and C2 passing.** Either the implementation differs from the literature in a way to find (move set, action normalisation), or the cited values were misremembered. Check against the papers before any physics use.
- **F4 alone fails.** The high-k₀ phase was misclassified. This does not block Stage 1b.

## Budget

- Development: about one session of coding, with C1 and C2 at negligible compute.
- Production: 3 volumes at k₀ = 3, plus a k₀ scan (5.0, 5.5, 6.0, 6.5, 7.0, 7.5) at N̄₃ = 8,000. Thermalisation about 10³ sweeps and measurement about 10³ sweeps each, at an estimated 10⁵–10⁶ moves per second with numba. The estimate is about 1 core-h; it will be measured after development. Cap 2 core-h, in-run stop at 1.9.
- The PI's PC is available if Stage 1b or Stage 2 needs longer runs.

## What Stage 1a cannot show

Nothing about matter or the CVM. It is a validated engine. The physics question (does mass remove cells by the induced-G amount?) starts in Stage 1b and is answered in Stage 2.

## Erratum (2026-12-06, after the Stage 1a run; forecasts not re-scored)

F1's "literature about 6.24" was quoted from memory and is wrong. The original paper (hep-th/0011276) reports k₀꜀ ≈ 6.64 for periodic time at T = 64 with N₃ = 16,000 and 64,000, and 6.42 for a free-boundary example. Both lie inside F1's window, so the frozen criterion is unchanged. See `results/EX-GC122/EX-GC122_stage1a_note.md`.
