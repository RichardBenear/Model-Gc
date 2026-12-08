# EX-GC127 Stage 2c plan — the long-wavelength covariance test on the mapped grid

2026-12-08 | EXPLORATORY | Claude | PI chose "Run Stage 2c, cap 1.5" on a decision card (22:42 UTC). Cloud, 4 workers, in-run stop 1.4. Estimate about 1.0 core-h. Committed before production. CVM, our construction.

## What changes from Stage 2b

Only the transverse momentum quadrature changes. It is now the mapped grid (a = 0.9) used in GC108–126: momenta u − a sin u with weights Π(1 − a cos u), in the three Bloch directions, 12 points each. z stays in real space (Lz = 64, uniform). Each cube's uniform vacuum (LNO) uses the same quadrature.

Everything else is as in the [Stage 2b plan](EX-GC127_stage2b_plan.md):
- spectrum C at μ = 0.2;
- q = 0.098 = 0.49μ;
- pure-gauge shear and TT wave at A = 0.05, 0.2, 0.5;
- forecasts N1–N3 unchanged.

**Development gates** (`results/EX-GC127/stage2c/gates.json`):
- **M1:** the planar engine with a constant metric equals the uniform formula on the mapped grid (1e-16).
- **M2:** with a = 0 the engine equals the Stage 2 engine (7e-16).

## Gate G0c (after phase 1, before phase 2)

The TT wave's LNO cost at A = 0.05, divided by q̂²A²/4 (the normalisation checked by Stage 2's V2 gate), must be positive. It must also lie within 5% of the linear engine's mapped-grid stiffness, **9.52e-5** (`src/exgc127s2b_diag.py`: L 20; L 12 gives 9.90e-5). If G0c fails, phase 2 does not run and the study is reported as unresolved.

## Forecasts (frozen, as in Stage 2b)

| | Pass if |
|---|---|
| N1 | \|R(0.05)\| ≤ 0.03 |
| N2 | \|R(A) − R(0.05)\| ≤ 0.02 for A = 0.2, 0.5 |
| N3 | ΔW_LNO(TT) > 0 at all A |

**Reported, not scored:** ΔW_LNO(TT)/A² against A (Einstein–Hilbert gives it constant for exp(fσ) waves), and the raw costs.

## Scripts

- Driver `src/exgc127s2c.py`.
- Scorer `src/exgc127s2c_score.py`.
- Recompute `src/exgc127s2c_recompute.py`.
