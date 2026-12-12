# EX-GC138 result: "one G" from a curved random spinor substrate in 2+1D (EXPLORATORY)

CVM, our construction. Plan `spec/EX-GC138_plan.md` (frozen, commit 2c57922; driver committed before production).
Run 2026-12-11, cloud, 4 workers; stopped by the in-run limit at 7.19 core-h (+0.2 post hoc diagnostic, ~0.1
recompute, a few cut jobs; total ~7.7 of 8). Status: PI CLOSED 2026-12-11 19:57 UTC.

## Conclusion
**Not decided, and the main forecast failed.** The covariant "one G" fit (F2) is rejected (chi^2 44 on 2 dof). But a
post hoc check shows why that cannot be read as physics yet: the curved construction is **not** invariant under a
longitudinal coordinate change (the kind of point re-spacing the conformal channel uses). Flat space written with
x2 -> x2 + (eps/k) sin(k x2) at eps 0.5 costs 2.57 +- 0.02, far more than the conformal signal. So the conformal
channel is dominated by construction error, and F2's failure says the construction needs work, not that the substrate
has two G's. The gravity-wave (TT) channel, whose kind of coordinate change was checked and costs nothing
(-0.0008 +- 0.0005), behaves exactly like one Newton coefficient, about 6x the continuum one, with no graviton mass.

## Scores (as frozen)
| item | result | pass |
|---|---|---|
| G1 gates | anti-Hermitian 9e-16; curvature check 3e-7; continuum cutoffs agree (all 7 points); **5 incomplete Voronoi stars, all in the reading-only L16 n2 conformal records** (none in scored points) | FAIL (narrow) |
| G2 transverse gauge | leftover -0.0008 +- 0.0005 vs 0.1 x 0.074 | pass |
| F1 no graviton mass | TT at k = 0: D = +0.006 +- 0.012 (bound 0.010) | pass |
| F2 one covariant action | chi^2 = 44.2, dof 2, p = 2.5e-10 | **FAIL** |
| F3 fit non-trivial | Newton-only fit chi^2 505, dof 4 | pass |

## Numbers (eps 0.5, PV m .3/.6/.9/1.2; D = lattice - continuum)
| point | k | n | lattice | continuum | D | D / I_R |
|---|---|---|---|---|---|---|
| TT, L12 n0 | 0 | 20 | -0.020 +- 0.012 | -0.026 | +0.006 +- 0.012 | - |
| TT, L16 n1 | 0.393 | 26 | -0.124 +- 0.011 | -0.021 | -0.102 +- 0.011 | 0.00274 |
| TT, L12 n1 | 0.524 | 28 | -0.095 +- 0.008 | -0.021 | -0.074 +- 0.008 | 0.00265 |
| conformal, L16 n1 | 0.393 | 26 | -0.334 +- 0.033 | +0.110 | -0.444 +- 0.033 | -0.0032 |
| conformal, L12 n1 | 0.524 | 28 | -0.220 +- 0.021 | +0.081 | -0.301 +- 0.021 | -0.0029 |
| TT, L16 n2 (reading) | 0.785 | 15 | -0.465 +- 0.016 | -0.029 | -0.436 | 0.0029 |
| conformal, L16 n2 (reading) | 0.785 | 15 | +10.14 +- 0.07 | +0.356 | +9.78 | breakdown |

Each channel on its own scales like a pure Einstein-Hilbert term (D / I_R constant across k), but with opposite
signs in the two channels, which no single covariant action can produce. The TT channel stays consistent up to
k = 0.785 (D/I_R 0.0029). Lattice TT Newton coefficient ~ 0.0033 vs continuum ~ 0.00057.

## Post hoc diagnostic (not in the plan; results/EX-GC138/diag, src/exgc138_diag.py)
Longitudinal pure gauge (g22 = (1 + eps cos k x2)^2, points mapped), L12 n1, eps 0.5, 8 samples: leftover
**2.569 +- 0.024**. The transverse gauge (G2) costs nothing, the longitudinal one costs a lot. Likely cause: the
second-order normal-coordinate star construction is not accurate when the coordinate scale changes by ~40% across an
edge (eps k l ~ 0.4); the error enters at the same order as the curvature terms.

## Recompute (src/exgc138_recompute.py)
Dense log-dets 3e-11; k = 0 continuum target by the 3D image sum -0.02584 vs spectral -0.02578 (0.2%, within the
cutoff systematic); curvature integrals from sympy agree to 1.3e-5; fit chi^2 identical.

## What would fix it (suggested next step)
Make the curved construction exactly intrinsic for these one-coordinate metrics: compute the stars in coordinates
where the metric is locally flat to higher order (exact for x2-only metrics: use proper distance along x2, i.e. the
remap, plus third-order normal coordinates), then require the longitudinal gauge leftover to be small before any
rerun. The TT channel could be rerun at the same time with the transverse and longitudinal gauge checks as gates.
