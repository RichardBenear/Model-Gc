# EX-GC134 note — GC129's three misses were grid error: on a converged grid, one G is 0.996 and the wave cost stays quadratic to 0.8%

2026-12-10 | EXPLORATORY | Claude | [Plan](../../spec/EX-GC134_plan.md) (frozen before the run) | PI go-ahead on decision card 19:59 UTC ("Run core, cap 8 core-h (cloud)"). Used **7.74 core-h** of 8: phase 0 gates and linear reference 0.40, production 6.96, post hoc linear L 24 check 0.38. The development probe (0.83 core-h) ran before the plan and is outside the ledger. Cloud, Linux, 4 workers, Python 3.13.18, numpy 2.5.3, scipy 1.18.1. **PI CLOSED 2026-12-10 22:26 UTC** (Richard: "close gc134"); registered verdicts unchanged (C6 fail stands). CVM, our construction. Design, implementation, runs: Claude.

## Result first

**Eleven of twelve scored checks pass (G0, C1–C5). C6, the cross-check against the linear engine, fails narrowly on one part.**

- **The grid error is gone by Lt 20.** Every tracked quantity changes 4–25× less between Lt 18 and 20 than between Lt 14 and 16 (C1). The tensor stiffness moves by 0.02% from 18 to 20, and κ_CN by 0.0005 (C2, the test that failed as S1 in GC129).
- **One G: r_G = 0.9959 ± 0.0005** (C3; GC129 at Lt 12: 0.921). The P3 miss was grid error.
- **Wave cost growth: −0.76% ± 0.05%** (C4; GC129 at Lt 12: −2.5%). The N2 miss was grid error. The remaining −0.8% does not shrink with the grid, so it belongs to the s = 1 lattice.
- **Light bending γ = 0.991 and the clock constraint κ_CN = −0.005 still pass** (C5).
- **Linear engine cross-check (C6), mixed.** The tensor stiffness agrees to 0.04% and r_G to 0.010 (both pass). κ_CN and κ_NI each differ by 0.0103, just over the 0.01 bound. Post hoc, refining the linear engine from L 20 to 24 closes about a fifth of the κ_CN gap (0.0103 → 0.0085), so most of the gap is a real difference between the two engines' z treatment. It is about 1% of a tensor-wave cost.

## Scores (registered, not re-scored)

| | Forecast | Result | Verdict |
|---|---|---|---|
| G1 | GC129 gates rerun; three Lt 14 uniform records recomputed ≤ 1e-12 | all GC129 gates pass; records identical (0.0) | pass |
| G2 | linear TT at L 20 = GC129's K_ref ≤ 1e-10 | 0.0 | pass |
| G0 | \|K(16)/K_ref − 1\| ≤ 0.01 | −0.10% | pass |
| C1 | \|X(20) − X(18)\| < \|X(16) − X(14)\| for K, r_G, κ_CN, g_TT | K 1.4e-7 < 5.0e-7; r_G 4.9e-4 < 1.2e-2; κ_CN 4.6e-4 < 3.0e-3; g_TT 5.1e-4 < 5.0e-3 | pass |
| C2 | \|K(20)/K(18) − 1\| ≤ 0.005, \|Δκ_CN\| ≤ 0.005 | 0.00023, −0.00046 | pass |
| C3 | \|r_G(20) − 1\| ≤ 0.03 | 0.9959 | pass |
| C4 | \|g_TT(20) − 1\| ≤ 0.02 | 0.9924 | pass |
| C5 | \|γ − 1\| ≤ 0.03, \|κ_CN\| ≤ 0.03 | 0.9910, −0.0049 | pass |
| C6 | K within 0.5%; \|Δκ_X\| ≤ 0.01 (CN, CI, NI); \|Δr_G\| ≤ 0.015 | K −0.04%; Δκ CN −0.0103, CI −0.0011, NI −0.0103; Δr_G 0.0097 | **FAIL** (κ_CN, κ_NI) |

## The grid sequence (Lt 10–14 are GC129 records, reused unchanged)

| Lt | K / K_ref − 1 | κ_CN | κ_CI | κ_NI | r_G | γ | g_TT − 1 |
|---|---|---|---|---|---|---|---|
| 10 | −5.4% | −0.0452 | | | | | |
| 12 | −1.98% | 0.0090 | 0.5989 | −0.3498 | 0.9214 | 1.0170 | −2.47% |
| 14 | −0.19% | −0.0024 | 0.5643 | −0.3412 | 0.9863 | 0.9954 | −1.52% |
| 16 | −0.10% | −0.0054 | 0.5592 | −0.3414 | 0.9983 | 0.9887 | −1.02% |
| 18 | −0.06% | −0.0044 | 0.5602 | −0.3409 | 0.9954 | 0.9910 | −0.82% |
| 20 | −0.04% | −0.0049 | 0.5598 | −0.3410 | 0.9959 | 0.9910 | −0.76% |
| EH | | 0 | 0.5556 | −0.3333 | 1 | 1 | 0 |
| linear L 20 | 0 | 0.0055 | 0.5608 | −0.3307 | 0.9862 | 1.0111 | |

- **Frozen estimate: X∞ = X(20), with u = |X(20) − X(18)|.** The values are r_G 0.9959 ± 0.0005, γ 0.99095 ± 0.00005, κ_CN −0.0049 ± 0.0005 and g_TT 0.9924 ± 0.0005.
- **Aitken (reported, not scored):** r_G 0.9958 and g_TT 0.9925, the same within u.
- **Convergence pattern.** As the probe forecast, the sign of the correction alternates (r_G overshoots to 0.998 at Lt 16, then settles). The errors fall by roughly 5–25× per two grid points.

**Separate recompute** (`src/exgc134_recompute.py`): it re-solves the PV weights by least squares, sums flavour by flavour from the raw arrays, and does the static solve by the 3 × 3 Lagrange route at every Lt. It agrees with the scorer to ≤ 1.4e-5 relative on K, ≤ 5e-5 on κ_CN and ≤ 4e-4 on r_G and γ (as in GC129, the difference comes from the weight solve). No verdict changes. Shared dependencies: the raw records and the engine.

## Post hoc (logged before running, not scored)

Linear engine at L 24 for TT and CN (`src/exgc134_posthoc.py`, `posthoc_linear_L24.json`): K changes by 6e-6 relative, while κ_CN^lin goes from 0.0055 (L 20) to 0.0036 (L 24). The linear engine's own κ_CN is therefore not converged at L 20 (it moves toward the planar value), but the remaining gap of 0.0085 is larger than that step. The planar κ values are converged to 5e-4 (C2), so the offset sits in the linear engine's grid or in the difference between the two z treatments (planar: Lz = 64 real space, uniform; linear: mapped Bloch z with an off-grid external q). It is not resolved here. It changes r_G by 0.01, inside every GR bound.

## What this means

- **GC129's construction passes all its one-G and wave-form tests once the transverse grid is converged.** It is the ghost-free spinor counted vacuum with a nonlinear spin connection, number = volume and LNO. Its results are:
  - one G for clocks and waves to 0.4% (r_G 0.996);
  - light bending γ 0.991;
  - the clock acting as a constraint (κ_CN −0.005 of a tensor wave);
  - tensor-wave cost quadratic to 0.8% at amplitude 0.6.
- **What is left is lattice-spacing error at s = 1, not grid error.** The leftovers are γ −0.9%, g_TT −0.8% and r_G −0.4%. They are the size of GC118's s = 1 covariance errors (~2%). Removing them would need s = 1/2 (about 20× the cost), which this study does not attempt.
- **GC129's registered fails (P3, N2, S1) stand as registered.** This study shows prospectively that they were grid error.
- **For the paper:** the open question "GC129's three misses" can be answered. They were transverse-grid error, removed with frozen forecasts. The caveats are the s = 1 residuals above and the 0.01 κ offset between the two engines.

## Caveats

- Same scope as GC129: planar symmetry, one scale (s = 1), Euclidean, external dust source.
- GC129's N1, N3 and N4 (coordinate freedom, nonlinear clock constraint, NI growth) were not re-run on the fine grid (optional Phase 3, not approved). The grid trend of the 2% coordinate-freedom residual is still unmeasured.
- The C6 κ offset is unexplained.

## Files

- `src/exgc134.py` (driver, phase 0), `src/exgc134_score.py`, `src/exgc134_recompute.py`, `src/exgc134_posthoc.py`, `src/exgc134_dev.py`.
- `results/EX-GC134/`: `gates.json`, `linear_reference.json`, `G0.json`, `records/` (Lt 16, 18, 20), `EX-GC134_results.json`, `EX-GC134_recompute.json`, `posthoc_linear_L24.json`, `dev_flatconv*.json`, `run.log`.
