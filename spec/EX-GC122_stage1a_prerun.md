# EX-GC122 Stage 1a pre-run implementation note

2026-12-06 | EXPLORATORY | Claude | PI go-ahead 00:57 UTC ("go ahead with stage 1a"), cap 2 core-h, in-run stop 1.9. CVM, our construction. Plan: `spec/EX-GC122_stage1_plan.md`. Committed **before** the gate of record for the production engine and before any production run. The forecasts F1–F4 are unchanged; this note fixes what the plan left open and records development findings that changed the run settings.

## Engines

- **Reference engine** `src/exgc122_cdt.py` (pure Python, dict-based): moves (2,6)/(6,2), (2,3)/(3,2), (4,4) with the acceptance ratios in its docstring. About 1e5 moves/s.
- **Production engine** `src/exgc122_nb.py` (numba, tetrahedron-neighbour tables, as the plan specified). Same ensemble; proposals pick a tet uniformly, so the acceptance ratios differ (docstring) but target the same e^(−S). About 8e5 moves/s at N₃ = 8,000. `to_py` converts a configuration to the reference engine for the C1 checks.

## Development findings (before this note)

1. **C1 holds in both engines**: no failure in 3e6 reference-engine moves at T = 8 (checked every 1e5) or in the numba development runs.
2. **C2 on the reference engine.** The plan's "exact enumeration" is implemented as an exact identity between macrostates i = (N₀, N₃) and j linked by a move pair: H_j/H_i = ⟨n_fwd⟩_i / ⟨n_rev⟩_j · e^(−(S_j − S_i)), where H is the sampled histogram and ⟨n⟩ are exact counts of valid moves in the sampled configurations (`count_moves`). It tests that the chain samples e^(−S), not only that it is reversible. Flux balance (accepted i→j equals j→i) is a second check. Score: χ² over macrostate pairs with ≥ 2,000 samples each, jackknife errors over independent chains, pass if χ² ≤ dof + 2√(2 dof).
   - First run, 10⁷ moves (20 chains × 5e5), T = 3: (2,6)/(6,2) χ² 144.6 against bound 139.7 (**narrow fail**, max |z| 3.9); (2,3)/(3,2) 131.9 / 155.5 pass; flux 87.9 / 269.6 pass. Mean z +0.16, mixed signs.
   - Diagnostic rerun, 8×10⁷ moves (40 chains × 2e6, new seeds): all three pass (148.6/190.2, 180.1/208.0, 117.5/366.3); the worst earlier pair (13,47)→(14,51) went from +0.067 ± 0.018 to +0.002 ± 0.009.
   - Reading: the 10⁷-move run was underpowered for its own error estimate (jackknife over 20 short chains), not a bias. A 4-chain pilot of the numba engine also over-ran its bound with no mean offset, which supports this. Records: `results/EX-GC122/gates.json`, `gates_long.json`. **Disclosed as a deviation**: the plan's C2 size (10⁷) is replaced by the 8×10⁷ form below.
3. **Thermalisation is far slower than the plan's 10³ sweeps.** From the minimal start at T = 32, N̄₃ = 8,000, k₀ = 3, several blobs take about 1.4×10⁴ sweeps to merge into one. A start already grown as one blob (forced (2,6) moves in the central slices, then the normal chain) gives a single blob plus a stalk at once, with a similar extent once the minimal start has merged. The plan's 10³ + 10³ sweeps would have measured an unthermalised state; it said the sweep counts would be set after development.

## Gate of record for the production engine (run after this commit)

- **C2:** `python src/exgc122_gates.py --nb`. Numba engine, T = 3, k₀ 1.0, k₃ 1.15, ε 0.005, N̄ 55; 40 chains × 2×10⁶ moves (seeds 7000–7039), exact counts every 500 moves, 2×10⁴ burn-in moves. Pass if all three statistics (26/62, 23/32, flux) are within their bound. Record `gates_nb.json`.
- **C1 in production:** neighbour-table check plus the full `check_manifold` (each slice a connected S², N₂ = 2N₃, Euler 0, every edge link a circle, every vertex link an S²) every 10⁷ moves and at the end of each job. The plan's 10⁵ is dropped because at 8e5 moves/s a check every 0.1 s would double the cost; disclosed.
- If C1 or C2 fails, F1–F4 are reported as unresolved (plan rule unchanged).

## Production settings (frozen)

- `src/exgc122_run.py`. T = 32, ε = 0.002, numba engine.
- Start: minimal configuration grown to N̄₃ as one blob in slices 16−h … 15+h, with h = round(8 (N̄₃/8000)^(1/3)) (h = 6, 8, 10). This sets only the initial condition.
- 5,000 thermalisation sweeps; k₃ tuned during the first 2,000 (k₃ ← k₃ + 2ε(⟨N₃⟩ − N̄₃) every 10 sweeps), then frozen. Then 15,000 measurement sweeps, recording every 10th (1,500 samples). A sweep = N̄₃ attempted moves.
- Jobs: k₀ = 3 at N̄₃ = 4,000, 8,000, 16,000; k₀ = 5.0, 5.5, 6.0, 6.5, 7.0, 7.5 at 8,000. About 1.5×10⁹ moves, estimated 0.6 core-h. Development, pilots and gates before production are about 0.75 core-h (upper bound), so the driver's in-run stop at 1.9 counts from 0.75.

## Scoring (frozen; `src/exgc122_score.py`)

- Samples used: |N₃ − N̄₃| ≤ 2% N̄₃.
- Mean profile: each sample's N₂(t) (spatial triangles in slice t) is rolled so its centre of volume (circular mean of t weighted by N₂) sits at t = 16, then averaged.
- Fit: slices with mean N₂ > 5% of the peak; model A cos²((t − t₀)/w) (zero for |t − t₀| ≥ πw/2), least squares in A, t₀, w. RMS = root-mean-square residual over those slices ÷ peak.
- **F2:** RMS < 5% at k₀ = 3 and at k₀ = 5 (N̄₃ = 8,000). Both required.
- **F3:** k₀ = 3, N̄₃ = 4k/8k/16k: least-squares slope of ln w against ln N̄₃ in [0.28, 0.38] and of ln A in [0.60, 0.74]. Both required.
- **F4:** k₀ = 7.5: RMS > 15%, or more than half of all (sample, slice) entries at the minimum slice size N₂ = 4.
- **F1:** ⟨N₀/N₃⟩ at each scan point 5.0 … 7.5; the transition is the adjacent pair with the largest increase, k₀꜀ its midpoint. Pass if k₀꜀ ∈ [5.5, 7.0], the point below is extended (RMS ≤ 15% and not F4-decoupled) and the point above is F4-decoupled. Hysteresis or two-state histograms are not tested (single runs).
- Reported, not scored: fits on the first and second half of the measurement (stationarity), the integrated autocorrelation time of N₀ in samples, acceptance rates, k₃.

## Separate recompute

`src/exgc122_recompute.py`, written after the runs: different alignment (centre of the heaviest 9-slice window), fits by a grid search, N₀/N₃ and the minimum-size fraction recomputed from the raw records. Shared dependency: the raw records.
